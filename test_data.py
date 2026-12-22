import datetime as dt, json, tempfile, unittest, base64
from pathlib import Path
from unittest.mock import patch
import numpy as np
import update_weather as w
class Tests(unittest.TestCase):
 def setUp(self): self.now=dt.datetime(2026,12,10,22,tzinfo=w.UTC);self.run=self.now.replace(hour=12);self.ts=[self.run+w.H*i for i in range(1,5)]
 def test_units(self):
  self.assertEqual(w.unit_factor('m'),1000);self.assertEqual(w.unit_factor('kg m**-2'),1);self.assertRaises(ValueError,w.unit_factor,'K')
 def test_encoding(self):
  a=np.zeros(w.N);a[:4]=[1.25,np.nan,-1,655.34];x=np.frombuffer(base64.b64decode(w.encode(a)),dtype='<u2');self.assertEqual(x[:4].tolist(),[125,65535,65535,65534]);self.assertTrue(w.valid_frame(w.encode(a)));self.assertFalse(w.valid_frame('bad'))
 def test_accumulation(self):
  f={6:np.full(w.N,2.),12:np.full(w.N,5.),24:np.full(w.N,7.)};m=w.model_frames(self.run,self.ts,f,True);self.assertEqual(np.frombuffer(base64.b64decode(m['frames'][1]),dtype='<u2')[0],300);self.assertEqual(m['frames'][2:],[None,None]);m=w.model_frames(self.run,self.ts,f,False);self.assertEqual(np.frombuffer(base64.b64decode(m['frames'][1]),dtype='<u2')[0],500)
 def test_negative_delta(self):
  x=w.delta(np.array([1.,2.,3.]),np.array([.98,1.,4.]));self.assertEqual(x[0],0);self.assertTrue(np.isnan(x[1]));self.assertEqual(x[2],1)
 def test_gfs_range(self):
  text='1:0:d=2026121000:APCP:surface:0-6 hour acc fcst:\n2:150:d=2026121000:TMP:surface:6 hour fcst:\n3:800:d=2026121000:APCP:surface:5-6 hour acc fcst:';self.assertEqual(w.gfs_range(text,6),(0,149));self.assertRaises(ValueError,w.gfs_range,text,12)
 def test_grid(self):
  idx=w.remap_indices(w.LAT.ravel(),w.LON.ravel());np.testing.assert_array_equal(idx,np.arange(w.N));self.assertRaises(ValueError,w.remap_indices,np.array([0]),np.array([0]))
 def test_horizon(self):
  t=w.timeline(self.now);self.assertEqual(len(t),56);self.assertEqual(t[1]-t[0],w.H);self.assertEqual(w.needed(self.run,self.ts,True,18),[6,12,18]);self.assertEqual(w.candidates(self.now)[0].hour,12)
 def test_long_horizon_limits(self):
  t=w.timeline(self.now)
  self.assertEqual(t[-1]-t[0],55*w.H)
  older=self.run-dt.timedelta(hours=12)
  a=w.needed(older,t,True,360); b=w.needed(older,t,False,384)
  self.assertLessEqual(max(a),360);self.assertLessEqual(max(b),384)
  fields={h:np.full(w.N,h/6) for h in a}
  m=w.model_frames(older,t,fields,True)
  self.assertEqual(len(m['frames']),56)
  self.assertTrue(all(f is None for x,f in zip(t,m['frames']) if w.step_for(older,x)>360))
  self.assertTrue(any(f is not None for f in m['frames']))
 def test_old_align(self):
  f=w.encode(np.ones(w.N));old={'grid':w.GRID,'times':[w.iso(t) for t in self.ts],'models':{'ecmwf':{'run':w.iso(self.run),'frames':[f]*4}}};m=w.old_model(old,'ecmwf',[self.ts[1],self.ts[-1]+w.H]);self.assertEqual(m['frames'],[f,None])
 def test_stale_model_rejected(self):
  f=w.encode(np.ones(w.N));old={'grid':w.GRID,'times':[w.iso(t) for t in self.ts],'models':{'ecmwf':{'run':w.iso(self.run),'frames':[f]*4}}};self.assertIsNone(w.old_model(old,'ecmwf',self.ts,self.run+dt.timedelta(hours=37)))
 def test_icon_url(self):
  self.assertIn('/12/tot_prec/icon_global_icosahedral_single-level_2026121012_006_TOT_PREC.grib2.bz2',w.icon_url(self.run,'tot_prec',6));self.assertIn('time-invariant_2026121012_CLAT',w.icon_url(self.run,'clat'))
 def test_atomic_and_partial_publish(self):
  with tempfile.TemporaryDirectory() as td:
   path=Path(td)/'forecast.json';w.save_atomic(path,{'old':True});before=path.read_bytes()
   with patch.object(w,'fetch_ecmwf',side_effect=OSError('offline')):self.assertEqual(w.main(['--output',str(path),'--models','ecmwf']),1)
   self.assertEqual(path.read_bytes(),before)
   def fake(run,times):return {'run':w.iso(run),'frames':[w.encode(np.ones(w.N))]*len(times)}
   with patch.object(w,'fetch_ecmwf',side_effect=fake):self.assertEqual(w.main(['--output',str(path),'--models','ecmwf']),0)
   o=json.loads(path.read_text());self.assertEqual(list(o['models']),['ecmwf']);self.assertEqual(len(o['times']),56)
if __name__=='__main__':unittest.main(verbosity=2)
