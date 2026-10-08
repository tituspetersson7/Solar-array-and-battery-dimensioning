# EIEN90 — off-grid PV and battery for a village

Minute-resolution weather, PV output and village demand, used to size a PV array and a
battery together and to test the design on new simulated years.

## Layout

```
MATLAB/
├── setup_project.m   puts every folder below on the path; every script calls it first
├── Common/           shared by all parts: config_site (the site table), month_names,
│                     fill_defaults, fmt_duration
├── Generator/        weather and PV: clear sky, clouds, temperature, wind, PV power
│   ├── lib/          data/ irradiance/ weather/ pv/
│   ├── cache/        NASA POWER downloads and intermediate results (regenerable)
│   └── figures/
├── Consumer/         village demand: RAMP household surrogate + climate devices + infrastructure
│   ├── lib/  data/  figures/
│   └── ramp_python/  offline Python pipeline that builds data/ramp_tiers.mat
├── System/           PV + battery: years, lifetimes, sizing, dispatch
│   └── lib/
└── Results/          system results: banks of simulated years, designs, figures, log
```

In every part, the scripts you run sit at the top of the folder and the functions they
call sit in `lib/`. Each part has its own README with the details:
[Generator](Generator/README.md), [Consumer](Consumer/README.md).

Open any script and press F5. It works from any current folder: the first lines put the
project on the path (`setup_project`), and every file location is resolved from there.

## How the parts fit together

```
system_setup(site, N, tier_share, start_date)        System/lib    -> C
  site, NASA POWER data, clear-sky fit, kbar, village settings, RAMP statistics
system_year(C, nd, seed)                              one realisation of nd days
  Generator: wind, clouds, temperature, PV  (solar time)
  solar_to_clock                                      -> local clock time
  Consumer: village_demand, driven by the same temperature
system_lifetime / size_system / run_lifetime          years stacked into lifetimes,
                                                      sizing, minute-by-minute dispatch
```

## Scripts

| Script | What it does | Writes |
|---|---|---|
| **Generator** | | |
| `run_day` | one simulated day: wind, irradiance, temperature | `cache/DaySim.mat` |
| `view_irradiance`, `view_temperature` | plot the last `run_day` | `figures/res_day_*.pdf` |
| `validate_clearsky` | clear-sky layer alone, month table | — |
| `validate_clouds` | clear-sky index distribution against the three-state model | `figures/kc_histograms.pdf` |
| `validate_persistence` | sensitivity to the cloud persistence `T_ref` | `figures/persistence_sweep.pdf` |
| `validate_slow_layer` | daily clear-sky index against NASA (minutes); calls `view_slow_layer` | `cache/slow_layer_results.mat`, `figures/slow_layer_*.pdf` |
| `validate_temp_series` | continuous temperature series: spread, persistence, midnight step | — |
| `validate_wind` | wind and temperature against NASA, diurnal shapes | `figures/diurnal_shapes.pdf` |
| **Consumer** | | |
| `test_surrogate` | smoke test of the household surrogate, every tier, both sites | — |
| `explore_ramp_tiers` | tables and figures of what is inside `ramp_tiers.mat` | — |
| `validate_aggregate` | tests the two large-village approximations of `village_demand` | — |
| `validate_demand_scaling` | `run_scaling = false`: energy breakdown (minutes); `true`: ρ, N\*, κ_N (hours) | `Results/DemandScaling.mat`, `figures/DemandScaling_*.pdf` |
| **System** | | |
| `validate_system` | **the main run**: sizes array and battery for both sites, tests the design on new years | `Results/SystemSizing_<site>.mat/.pdf`, `SystemSizing_sites.pdf`, `validate_system_log.txt` |
| `plot_net_power` | daily and seasonal phase of PV and demand at the design array | `Results/NetPower_sites.pdf` |

## Where the parameters live

| What | File |
|---|---|
| sites (coordinates, time zone, summer time, NASA period) | `Common/config_site.m` |
| weather and PV model | `Generator/config_model.m` |
| village and demand (ownership, devices, behaviour) | `Consumer/village_config.m` |
| household appliance catalogues per tier | `Consumer/ramp_python/tiers.py` (then regenerate `ramp_tiers.mat`) |
| sizing and test settings | top of `System/validate_system.m` (all options: `size_system`, `run_lifetime`) |

## Saved results and when they are rebuilt

`validate_system` keeps the simulated years in `Results/Bank_<site>.mat` (about 800 MB
each, several hours to generate) and the design in `Results/SystemSizing_<site>.mat`.
They are reused as long as the village settings (`village_config`, plus N, tier shares and
`hh_seed`) and the model parameters (`config_model`) are unchanged. **Changing any of
those, or the bank settings `year_start`, `slow_layer`, `seed0`, or asking for more years
than are saved, means the next run regenerates the banks.** Sizing settings such as
`p_design` or `N_design` only redo the sizing, which takes minutes.

`Generator/cache/` can be deleted at any time; NASA data is downloaded again on demand.
