# ATHAR — public weather feed
This repository publishes only public numerical forecasts (ECMWF IFS and NOAA GFS). Do not upload the ATHAR application, internal reports, access credentials, or employee data here.
- Create a separate public repository (e.g. athar-weather-feed) with default branch main.
- Put these files in its root, preserving .github/workflows/weather.yml.
- Open Actions > ATHAR Weather Auto Update > Run workflow. Review the log and confirm forecast.json is created and its generatedAt and models are current.
- The job runs every 6 hours (03:25, 09:25, 15:25, 21:25 Saudi time), subject to GitHub scheduling delays and provider availability. Failed runs do not overwrite the last valid forecast.
- After the first successful run, use the actual Raw URL of forecast.json in ATHAR/public/weather/config.json as forecastUrl. Keep refreshMinutes: 30 and staleHours: 24. Deploy Firebase Hosting once, then verify the live monitor and its timestamp. Never set a fictitious URL or publish placeholder forecasts.
- If one source fails, the updater can retain its aligned recent model run; older than 36 hours is excluded. The UI shows gaps as missing; it never treats missing precipitation as zero.
- If both sources fail, investigate the Actions log. Enable Actions notifications if desired. No uptime guarantee: upstream availability, GitHub limits and scheduling apply.
