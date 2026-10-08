# Universal household tiers from RAMP — behavioural load surrogate

Behavioural electricity demand for households at MTF tiers 1–5 (Bhatia & Angelou 2015),
**independent of site**: a tier-3 household is the same in Dodoma and Malmö. Everything
site-dependent — darkness, refrigeration, fans, AC, heating, base load, infrastructure —
belongs to the MATLAB layer.

## What you use in MATLAB

```matlab
S = load('ramp_tiers.mat');
doy = (1:365)';  daytype = double(weekday(datetime(2023,1,1) + doy - 1) == 1 | ...
                                  weekday(datetime(2023,1,1) + doy - 1) == 7);
st = config_site('malmo');
[M, off] = dark_awake_mask(st.lat, st.lon, st.utc, st.dst, doy, S.wake_min, S.bed_min);
rng(k);                                        % realisation k, reproducible
L = household_surrogate(S, 3, daytype, M);     % [365*1440 x 4] W: lighting, phone, cooking, other
```

* **Columns**: 1 lighting, 2 phone, 3 cooking, 4 other. Which are *critical* is decided in
  the dispatch (suggested: lighting and phone always; cooking where electricity is the only
  way to cook; other never).
* **Time axis is local clock time.** The PV model runs in solar time: demand at clock minute
  `t` belongs to solar minute `t - off(t)`. Malmö: 8 min (winter), 68 min (summer time);
  Dodoma: 37 min.
* **Not included**, add in MATLAB: base/standby, refrigeration, fans, AC, space heating,
  household intensity factor, occupancy (zero the columns on away days), infrastructure.
* Cost: about 2 s per household-year in Octave, faster in MATLAB. For large N, sum a few
  hundred households and use the aggregate shortcut (mean N·μ, variance N·σ²) above that.

## Validation (held-out RAMP households, never used in fitting)

`ramp_python/validate_surrogate.py` → `figures/val_surrogate_spread.pdf`,
`figures/val_surrogate_peaks.pdf`. Aggregating N = 1…100 households, surrogate vs RAMP:
spread about the mean curve within ~7 % (minute) and ~5–9 % (hour); day-to-day spread
within sampling noise; energy per household exact; 99.9th-percentile peak within ~10 %
(single tier-3 household: −16 %). Both fall as N^(-1/2). Lighting on-fraction statistics match.

## Method

Per tier, channel and day type, RAMP generates 2 184 single-household days. Stored:
mean curve, empirical quantiles per 15-min bin, daily-energy mean and spread, hourly
spread. The surrogate maps a latent AR(1) signal (correlation time `tau`) through the
quantile table of each bin (Gaussian copula), then shifts each day's latent so that the
day's energy equals a draw from RAMP's daily-energy distribution. `tau` is calibrated so
the hourly spread matches RAMP. Lighting: RAMP measures the on-fraction of installed
lighting inside a reference dark window; MATLAB applies the same scheme on each site's
dark-and-awake minutes. Channels are generated independently (RAMP cross-correlation ≤ 0.01).

## Files

```
Consumer/
├── village_config.m           settings per site: tiers, appliance ownership, heating, fans, ...
├── test_surrogate.m           smoke test: every tier, Malmö and Dodoma
├── explore_ramp_tiers.m       tables and figures of what is inside ramp_tiers.mat
├── validate_aggregate.m       tests the two large-village approximations of village_demand
├── validate_demand_scaling.m  spread against N: rho, N*, kappa_N → Results/, figures/
├── lib/                       functions (called by System/lib/system_year.m and the scripts above)
├── data/                      ramp_tiers.mat
├── figures/                   DemandScaling_*.pdf, val_surrogate_*.pdf, average_day_tiers.pdf
└── ramp_python/               offline Python pipeline that produces ramp_tiers.mat
```

Site coordinates, time zone and summer time come from `Common/config_site.m`.

| File | Role |
|---|---|
| `village_config.m` | Default village and site settings for `village_demand` |
| `lib/village_demand.m` | Demand of the whole village: behaviour + climate devices + infrastructure |
| `lib/household_surrogate.m` | One household's behavioural load (base MATLAB, Octave-tested) |
| `lib/dark_awake_mask.m` | Dark-and-awake minutes and clock–solar offset for any site |
| `lib/solar_to_clock.m` | Moves a solar-time series onto local clock time |
| `lib/demand_scaling.m` | Spread of aggregate demand against N, fit of CV²(N) = a/N + b |
| `lib/plot_demand_scaling.m` | Plot of a `demand_scaling` result with the fitted curve |
| `data/ramp_tiers.mat` | Statistics for tiers 1–5 (see field `dims`) |
| `ramp_python/tiers.py` | Appliance catalogues per tier — **provisional assumptions, justify or replace** |
| `ramp_python/ramp_engine.py`, `surrogate.py`, `generate_stats.py`, `validate_surrogate.py` | Python pipeline |
| `ramp_python/requirements.txt` | Pinned Python packages |

## Regenerating (after editing `tiers.py`)

Run inside `ramp_python/`; the outputs land there, then copy them over.

```bat
cd ramp_python
python -m venv rampenv
rampenv\Scripts\activate
pip install -r requirements.txt
python generate_stats.py run          &:: resumable; ~1 min
python generate_stats.py assemble     &:: -> ramp_tiers.mat         (copy to ../data/)
python validate_surrogate.py          &:: -> val_surrogate_*.pdf    (copy to ../figures/)
```
On macOS/Linux activate with `. rampenv/bin/activate`. RAMP 0.5.0 fails with NumPy 2 and
pandas ≥ 2.2, hence the pins in `requirements.txt`.
