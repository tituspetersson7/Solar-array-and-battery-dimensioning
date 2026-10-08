# EIEN90 — irradiance, temperature and wind generator

## Layout

```
Generator/
├── run_day.m               generate one simulated day → cache/DaySim.mat
├── view_irradiance.m       plot the irradiance side of the last run_day
├── view_temperature.m      plot the temperature side of the last run_day
├── validate_clearsky.m     clear-sky layer alone, no clouds
├── validate_clouds.m       clear-sky index distribution, both sites → figures/
├── validate_persistence.m  sensitivity to T_ref → figures/
├── validate_slow_layer.m   daily clear-sky index vs NASA → cache/, then view_slow_layer
├── view_slow_layer.m       plot the last validate_slow_layer → figures/
├── validate_temp_series.m  continuous temperature series (prints only)
├── validate_wind.m         wind and temperature vs NASA → figures/
├── config_model.m          all model parameters
├── generator_dir.m         locates this folder (for cache/ and figures/)
├── lib/
│   ├── data/               fetch_power, day_climatology
│   ├── irradiance/         clearsky, calibrate_clearsky, mean_kc, hs_states,
│   │                       hs_states_safe, hs_pdf, gen_cloud_day, gen_kbar_series
│   ├── weather/            gen_wind_day, gen_temp_ambient, gen_temp_series,
│   │                       estimate_phi_T, smooth_noise
│   └── pv/                 cell_temperature, pv_power
├── cache/                  NASA downloads, DaySim.mat, slow_layer_results.mat (regenerable)
└── figures/                exported PDFs
```

Sites are defined in `Common/config_site.m`, shared with the demand model.

## Use

Open `run_day.m`, set the site and day at the top, press F5. Then run
`view_irradiance` or `view_temperature` to look at the result. Neither
viewer generates anything: they read `cache/DaySim.mat`.

Nothing depends on the current working directory. Every script calls
`setup_project` (project root) first, and cache and figure paths are
resolved relative to `generator_dir`.

## Conventions

- **One wind series per day.** Within a simulated day, one wind series
  drives both the cloud persistence and the cell temperature (`run_day`,
  `system_year`), so the two are consistent.
- **Parameters live in `config_model.m`**, not scattered through scripts.
  Sites live in `Common/config_site.m`.
- **Functions are silent by default.** `calibrate_clearsky` and `mean_kc`
  take an optional `verbose` argument; `validate_clearsky` sets it.
- **The cache is disposable.** Delete `cache/` to force a re-download.
  The NASA file name carries a version tag, so adding a parameter to
  `fetch_power` invalidates old caches automatically.

## Model notes

Cell temperature uses the Nusselt–Jurgess form from Skoplaki & Palyvos
(2009), in which wind scales the temperature *rise* above ambient rather
than subtracting from it, so the cell never falls below air temperature.
At 1 m/s the wind factor is unity, recovering the standard NOCT
correlation.

Cloud persistence scales as 1/W: a cloud's transit across the sun takes
its width divided by the wind speed. `T_ref` is the persistence at the
reference wind `W_ref`.

`T_smooth_max` clamps persistence at 120 min. In calm conditions this
clamp binds — worth checking whether that matters at your site.
