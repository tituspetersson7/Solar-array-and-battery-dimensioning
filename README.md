# Solar array and battery dimensioning

Sizing a solar array and a battery for an off-grid village, using stochastic weather and
demand models instead of a single "typical year". Built as a mini-project for the course
EIEN90 (Lund University, LTH). MATLAB R2024b, plus a small offline Python pipeline for the
demand statistics.

## The idea

A design based on one average year fails in the bad years. This project instead:

1. **Generates weather** at minute resolution from NASA POWER data: clear-sky irradiance,
   a three-state cloud model with a slow layer on top (so cloudy spells persist across days),
   temperature and wind, all with seasonal correlation, and turns them into PV output.
2. **Generates village demand** with a behavioural household model fitted to
   [RAMP](https://github.com/RAMP-project/RAMP) output for the five tiers of the World Bank
   Multi-Tier Framework (Bhatia & Angelou, 2015), plus temperature-driven loads
   (cooling, fans, heating) and infrastructure.
3. **Runs Monte Carlo simulations**: hundreds of simulated years, minute-by-minute dispatch
   of the battery, and finds the smallest array and battery that meet a chosen reliability
   (for example that the village is supplied in 99 % of simulated years).

The weather generator is validated against the NASA data it was fitted to, and the demand
surrogate against held-out RAMP households (see the part READMEs).

The full write-up, with theory, validation and results, is in [`docs/EIEN90_Report.pdf`](docs/EIEN90_Report.pdf).

## Sites

The model is site-independent. NASA POWER is gridded data, so any coordinates work: a site
is just a latitude, longitude, time zone and summer-time flag. Two sites are used in the
report, **Dodoma** (Tanzania) and **Malmö** (Sweden), to show that the same model covers
very different climates. To add your own, add a `case` to
[`MATLAB/Common/config_site.m`](MATLAB/Common/config_site.m).

## Quick start

1. Open MATLAB, go to `MATLAB/` and open any script. It adds the project to the path itself
   (`setup_project`), so F5 works from any folder.
2. Start small with `MATLAB/Generator/run_day.m` (one simulated day, a few seconds), then
   `view_irradiance` and `view_temperature`.
3. The main run is `MATLAB/System/validate_system.m`. It sizes array and battery for each
   site and tests the design on new simulated years. **This is slow**: generating the
   simulated years takes hours and the intermediate banks are about 800 MB per site, so
   they are not in the repository.

NASA POWER data is downloaded on first use. No API key is needed, so an internet connection
is all that is required.

Python (only needed to regenerate the demand statistics in
`MATLAB/Consumer/data/ramp_tiers.mat`, which is already included):

```
pip install -r MATLAB/Consumer/ramp_python/requirements.txt
```

## Layout

| Folder | Contents |
|---|---|
| `MATLAB/Generator/` | weather and PV: clear sky, clouds, temperature, wind, PV power |
| `MATLAB/Consumer/` | village demand: household surrogate from RAMP, climate loads, infrastructure |
| `MATLAB/System/` | years, lifetimes, sizing and dispatch |
| `MATLAB/Common/` | site table and small shared helpers |
| `MATLAB/Results/` | saved designs and figures for Dodoma, Malmö and a low-tier Dodoma case |

Details, a script-by-script table and where each parameter lives are in
[`MATLAB/README.md`](MATLAB/README.md), with more in
[`Generator`](MATLAB/Generator/README.md) and [`Consumer`](MATLAB/Consumer/README.md).

## How this was made

The model design and the architecture of the work (which physical effects to model, how the
weather and demand generators fit together, how reliability is defined and how the system is
sized and validated) are mine. Most of the MATLAB code was generated with AI assistance,
because the course is about solar power and battery storage systems, not MATLAB programming,
and I chose not to spend the time learning the advanced MATLAB syntax. The course teacher
was aware of this and fine with it.

The course required a presentation of the project. I made and presented it myself; AI helped
with its formatting and design. The written report was an optional extra: I wrote it with AI
assistance, to document the work in full detail and because I see potential in developing
the project further.

## Licence

MIT, see [LICENSE](LICENSE).
