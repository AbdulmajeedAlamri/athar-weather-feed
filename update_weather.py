#!/usr/bin/env python3
"""Fetch only public forecast data. No Firebase credentials or employee records.
Output schema: UTC endpoints of nonoverlapping six-hour precipitation intervals;
uint16 little-endian, 0.01 mm, 65535 = missing, row-major north to south.
"""
import argparse, base64, bz2, datetime as dt, json, os, re, sys, tempfile, time
from pathlib import Path
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from scipy.spatial import cKDTree
UTC=dt.timezone.utc
GRID=dict(west=33.5,east=57.5,south=14.5,north=34.5,dx=.25,nx=97,ny=81)
N=GRID['nx']*GRID['ny']; H=dt.timedelta(hours=6)
LON,LAT=np.meshgrid(np.linspace(GRID['west'],GRID['east'],GRID['nx']),np.linspace(GRID['north'],GRID['south'],GRID['ny']))
TARGET=np.column_stack([LAT.ravel(),LON.ravel()]); IDS=('ecmwf','gfs')
SESSION=requests.Session(); SESSION.headers['User-Agent']='ATHAR-Weather/1.0 (open forecast data retrieval)'; SESSION.mount('https://',HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,status_forcelist=[429,500,502,503,504],allowed_methods=['GET'],respect_retry_after_header=True)))

def log(*a): print(*a,flush=True)
def iso(t): return t.astimezone(UTC).isoformat().replace('+00:00','Z')
def parse(t): return dt.datetime.fromisoformat(t.replace('Z','+00:00'))
def floor(t,h): return t.replace(hour=t.hour//h*h,minute=0,second=0,microsecond=0)
def hours(t): return int(t.total_seconds()/3600)
def http(url,headers=None,limit=80_000_000):
    with SESSION.get(url,headers=headers,timeout=(15,90),stream=True) as r:
        r.raise_for_status()
        if headers and 'Range' in headers and r.status_code!=206: raise ValueError('server ignored byte range')
        buf=bytearray()
        for block in r.iter_content(1024*1024):
            buf.extend(block)
            if len(buf)>limit: raise ValueError('response exceeds expected size')
        return bytes(buf)
def unit_factor(unit):
    u=unit.lower().replace(' ','').replace('**','').replace('^','').replace('−','-')
    if u in ('m','mofwaterequivalent'):return 1000.
    if u in ('mm','kgm-2','kg/m2','kgm-2ofwaterequivalent'):return 1.
    raise ValueError('Unexpected precipitation unit '+unit)
def encode(a):
    if a is None:return None
    a=np.asarray(a).reshape(-1)
    if a.size!=N:raise ValueError('Grid length')
    out=np.full(N,65535,dtype='<u2'); valid=np.isfinite(a)&(a>=0)&(a<=655.34);out[valid]=np.rint(a[valid]*100).astype('<u2')
    if not valid.any():return None
    return base64.b64encode(out.tobytes()).decode('ascii')
def valid_frame(s):
    try:return isinstance(s,str) and len(base64.b64decode(s,validate=True))==N*2
    except Exception:return False

def delta(a,b):
    if a is None or b is None:return None
    d=b-a
    # Packing quantization may create tiny negative differences. Larger decreases are missing, not zero.
    return np.where(d>=-.15,np.maximum(d,0),np.nan)
def candidates(now,cycle=12,latency=8,count=2):
    first=floor(now-dt.timedelta(hours=latency),cycle)
    return [first-dt.timedelta(hours=cycle*i) for i in range(count)]
def timeline(now):
    start=floor(now,6);return [start+(i+1)*H for i in range(56)]
def step_for(run,t): return hours(t-run)
def model_frames(run,times,fields,accumulated):
    frames=[]
    for t in times:
        h=step_for(run,t)
        if h<6 or h%6: frames.append(None);continue
        if accumulated:
            a=fields.get(h-6) if h>6 else np.zeros(N,dtype=np.float32)
            v=delta(a,fields.get(h))
        else:v=fields.get(h)
        frames.append(encode(v))
    return {'run':iso(run),'frames':frames}
def needed(run,times,accumulated=False,maximum=384):
    out=set()
    for t in times:
        h=step_for(run,t)
        if 6<=h<=maximum and h%6==0:
            out.add(h)
            if accumulated and h>6:out.add(h-6)
    return sorted(out)

def grib_module():
    import eccodes
    return eccodes

def gget(e,g,key,default=None):
    try:return e.codes_get(g,key)
    except Exception:return default

def values(e,g,precip=True):
    a=np.asarray(e.codes_get_values(g),dtype=np.float64)
    missing=gget(e,g,'missingValue',None)
    if missing is not None:a[a==missing]=np.nan
    if precip:
        a*=unit_factor(str(e.codes_get(g,'units')));a[(a<-.15)|(a>100000)]=np.nan;a=np.maximum(a,0)
    return a

def check_run(e,g,run,h,accum):
    date=int(e.codes_get(g,'dataDate')); clock=int(e.codes_get(g,'dataTime'))
    if date!=int(run.strftime('%Y%m%d')) or clock!=run.hour*100:raise ValueError('Wrong forecast initialization')
    if int(e.codes_get(g,'endStep'))!=h or int(e.codes_get(g,'startStep'))!=(0 if accum else h-6):raise ValueError('Unexpected GRIB accumulation period')
    if str(gget(e,g,'stepType','accum'))!='accum':raise ValueError('Not accumulated precipitation')

def remap_indices(lat,lon):
    lat=np.asarray(lat).reshape(-1);lon=(np.asarray(lon).reshape(-1)+180)%360-180
    if lat.size!=lon.size:raise ValueError('Invalid coordinate arrays')
    keep=np.flatnonzero(np.isfinite(lat)&np.isfinite(lon)&(lat>=GRID['south']-1)&(lat<=GRID['north']+1)&(lon>=GRID['west']-1)&(lon<=GRID['east']+1))
    if not keep.size:raise ValueError('No Saudi grid coverage')
    # Longitude correction at local latitude; nearest source-cell point, not downscaled forecast.
    weight=np.cos(np.radians(TARGET[:,0].mean())); coords=np.column_stack([lat[keep],lon[keep]*weight]);dest=TARGET.copy();dest[:,1]*=weight
    dist,j=cKDTree(coords).query(dest,k=1)
    if np.max(dist)>.4:raise ValueError('Incomplete spatial coverage')
    return keep[j]

def regular_field(e,g):
    a=values(e,g); lat=e.codes_get_array(g,'latitudes');lon=e.codes_get_array(g,'longitudes');ix=remap_indices(lat,lon)
    if a.size!=len(lat):raise ValueError('GRIB geometry mismatch')
    return a[ix].astype(np.float32)

def from_message(blob,callback):
    e=grib_module();g=e.codes_new_from_message(blob)
    if g is None:raise ValueError('No GRIB message')
    try:return callback(e,g)
    finally:e.codes_release(g)

def gfs_range(index_text,h):
    rows=[]
    for line in index_text.splitlines():
        m=re.match(r'^\d+:(\d+):',line)
        if m:rows.append((int(m.group(1)),line))
    needle=f':APCP:surface:{h-6}-{h} hour acc fcst:'
    for i,(offset,line) in enumerate(rows):
        if needle in line and i+1<len(rows):return offset,rows[i+1][0]-1
    raise ValueError('Exact six-hour GFS precipitation not found')

def fetch_gfs(run,times):
    fields={};steps=needed(run,times)
    for h in steps:
        try:
            url=f'https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{run:%Y%m%d}/{run:%H}/atmos/gfs.t{run:%H}z.pgrb2.0p25.f{h:03d}'
            a,b=gfs_range(http(url+'.idx',limit=2_000_000).decode('ascii'),h)
            raw=http(url,{'Range':f'bytes={a}-{b}'},limit=20_000_000)
            if len(raw)!=b-a+1:raise ValueError('Incorrect range length')
            def read(e,g):check_run(e,g,run,h,False);return regular_field(e,g)
            fields[h]=from_message(raw,read);log('GFS',h,'ok')
        except Exception as ex:
            log('GFS',h,str(ex)[:220]);
            if len(fields)==0 and h==steps[0]:break
    return model_frames(run,times,fields,False)

def fetch_ecmwf(run,times):
    from ecmwf.opendata import Client
    steps=needed(run,times,True,360);fields={}
    if not steps:return model_frames(run,times,fields,True)
    with tempfile.TemporaryDirectory() as td:
        target=str(Path(td)/'tp.grib2')
        client=Client(source='aws',model='ifs',resol='0p25')
        client.retrieve(date=int(run.strftime('%Y%m%d')),time=run.hour,stream='oper',type='fc',step=steps,param='tp',target=target)
        e=grib_module()
        with open(target,'rb') as f:
            while True:
                g=e.codes_grib_new_from_file(f)
                if g is None:break
                try:
                    h=int(e.codes_get(g,'endStep'));check_run(e,g,run,h,True)
                    if h in steps:fields[h]=regular_field(e,g);log('ECMWF',h,'ok')
                finally:e.codes_release(g)
    return model_frames(run,times,fields,True)

def icon_url(run,var,h=None):
    v=var.upper(); directory=f'https://opendata.dwd.de/weather/nwp/icon/grib/{run:%H}/{var.lower()}/'
    file=f'icon_global_icosahedral_time-invariant_{run:%Y%m%d%H}_{v}' if h is None else f'icon_global_icosahedral_single-level_{run:%Y%m%d%H}_{h:03d}_{v}'
    return directory+file+'.grib2.bz2'
def icon_coords(run,var):
    def read(e,g):
        a=values(e,g,False);u=str(gget(e,g,'units','')).lower()
        if 'rad' in u or (np.nanmax(np.abs(a))<7 and 'degree' not in u):a=np.degrees(a)
        return a,gget(e,g,'uuidOfHGrid')
    return from_message(bz2.decompress(http(icon_url(run,var))),read)
def fetch_icon(run,times):
    steps=needed(run,times,True,180);fields={}
    if not steps:return model_frames(run,times,fields,True)
    lat,uid1=icon_coords(run,'clat');lon,uid2=icon_coords(run,'clon')
    if uid1 and uid2 and uid1!=uid2:raise ValueError('ICON coordinate grid mismatch')
    ix=remap_indices(lat,lon)
    for h in steps:
        try:
            def read(e,g):
                check_run(e,g,run,h,True);a=values(e,g);uid=gget(e,g,'uuidOfHGrid')
                if a.size!=lat.size or (uid and uid1 and uid!=uid1):raise ValueError('ICON grid mismatch')
                return a[ix].astype(np.float32)
            fields[h]=from_message(bz2.decompress(http(icon_url(run,'tot_prec',h))),read);log('ICON',h,'ok')
        except Exception as ex:
            log('ICON',h,str(ex)[:220]);
            if len(fields)==0 and h==steps[0]:break
    return model_frames(run,times,fields,True)

def old_model(old,id,times,now=None):
    try:
        m=old['models'][id];run=parse(m['run'])
        if now is not None and not dt.timedelta(0)<=now-run<=dt.timedelta(hours=36):return None
        if not run or old['grid']!=GRID or len(old['times'])!=len(m['frames']):return None
        lookup={iso(parse(t)):f for t,f in zip(old['times'],m['frames']) if valid_frame(f)}
        frames=[lookup.get(iso(t)) for t in times]
        if any(frames):return {'run':iso(run),'frames':frames}
    except Exception:pass
    return None

def save_atomic(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',encoding='utf8',dir=path.parent,delete=False,suffix='.tmp') as f:
        tmp=Path(f.name);json.dump(data,f,separators=(',',':'),allow_nan=False)
    try:os.replace(tmp,path)
    finally:tmp.unlink(missing_ok=True)

def main(argv=None):
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--models',nargs='+',choices=IDS,default=list(IDS));args=p.parse_args(argv)
    now=dt.datetime.now(UTC);times=timeline(now);old={}
    try:old=json.loads(args.output.read_text(encoding='utf-8'))
    except (OSError,ValueError):pass
    models={};fresh=0;fetchers={'ecmwf':fetch_ecmwf,'gfs':fetch_gfs,'icon':fetch_icon}
    for id in IDS:
        best=None
        if id in args.models:
            for run in candidates(now,6 if id=='gfs' else 12,6 if id in ('gfs','icon') else 8):
                try:
                    log('Fetching',id,iso(run));m=fetchers[id](run,times);score=sum(x is not None for x in m['frames'])
                    if score and (not best or score>sum(x is not None for x in best['frames'])):best=m
                    if score>=min(52, sum(6<=step_for(run,t)<=(360 if id=="ecmwf" else 384) for t in times)):break
                except Exception as ex:log(id,'failed:',str(ex)[:300])
        if best:fresh+=1;models[id]=best
        else:
            prev=old_model(old,id,times,now)
            if prev:models[id]=prev;log(id,'retained previous model run')
    if not fresh:log('No fresh forecast obtained; existing file unchanged.');return 1
    data={'schema':1,'generatedAt':iso(now),'grid':GRID,'times':[iso(t) for t in times],'models':models}
    save_atomic(args.output,data);log('Published',args.output,'models:',','.join(models));return 0
if __name__=='__main__':sys.exit(main())
