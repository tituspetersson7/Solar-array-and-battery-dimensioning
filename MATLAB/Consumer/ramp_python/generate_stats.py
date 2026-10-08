"""
Build universal tier statistics from RAMP and calibrate the surrogate.

    python generate_stats.py run [budget_s]    # resumable, one item per tier
    python generate_stats.py assemble          # -> ramp_tiers.mat

Per tier and channel (phone, cooking, other), per day type:
    mean curve, quantile table per 15-min bin, daily-energy mean/sd, hourly spread,
    calibrated correlation time tau.
Per tier, lighting: stationary quantiles of the on-fraction of installed lighting
while dark and awake, its correlation time, and the spread of its daily mean.
"""
import os, sys, time
import numpy as np
from scipy.io import savemat
import tiers, ramp_engine
from surrogate import (quantile_table, within_day_acf, daily_sd, block_sd, corr_matrix,
                       calibrate_channel, fit_lighting)

RUNS, DAYS, CAL_DAYS, OUT = 6, 364, 200, "items"


def path(t):
    return os.path.join(OUT, f"tier{t}.npz")


def process(t):
    t0 = time.time()
    parts = [ramp_engine.household_days(t, DAYS, seed=1_000_000 * t + k) for k in range(RUNS)]
    X = np.concatenate([p[0] for p in parts], axis=1); dt = np.concatenate([p[1] for p in parts])
    G = X.shape[0]
    mu = np.zeros((2, G, 1440)); Q = np.zeros((2, G, 96, 101)); Emean = np.zeros((2, G))
    acf = np.zeros((G, 241)); Esd = np.zeros(G); hsd = np.zeros(G); tau = np.zeros(G)
    dts = np.array([1 if (d % 7) >= 5 else 0 for d in range(CAL_DAYS)])
    for c in range(G):
        for d in (0, 1):
            mu[d, c] = X[c, dt == d].mean(0)
            Q[d, c] = quantile_table(X[c, dt == d])
            Emean[d, c] = X[c, dt == d].sum(1).mean() / 60e3
        acf[c], Esd[c], hsd[c] = within_day_acf(X[c], dt), daily_sd(X[c], dt), block_sd(X[c], dt)
        tau[c] = calibrate_channel([Q[0, c], Q[1, c]], hsd[c], Emean[:, c], Esd[c], dts)
    corr = corr_matrix(list(X), dt)
    L, _ = ramp_engine.lighting_days(t, 1000, seed=7_000_000 + t)
    n, p, _ = tiers.LIGHTING[t]
    light = fit_lighting(L[:, 17 * 60 + 30:22 * 60 + 30] / (n * p))
    np.savez(path(t), mu=mu, Q=Q, Emean=Emean, acf=acf, Esd=Esd, hsd=hsd, tau=tau, corr=corr,
             light_P=n * p, **{f"light_{k}": v for k, v in light.items()})
    return (f"tier {t}: kWh/day {Emean.mean(0).round(3)} tau {tau} | lighting {n*p} W, "
            f"on-fraction {light['mean']:.2f}, tau {light['tau']:.0f} ({time.time()-t0:.0f}s)")


def run(budget):
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    for t in tiers.TIERS:
        if os.path.exists(path(t)):
            continue
        if time.time() - t0 > budget:
            break
        print(process(t), flush=True)
    print("remaining:", [t for t in tiers.TIERS if not os.path.exists(path(t))])


def assemble():
    rows = [dict(np.load(path(t))) for t in tiers.TIERS]
    D = {k: np.stack([r[k] for r in rows]) for k in rows[0]}
    D["mu"] = D["mu"].astype(np.float32); D["Q"] = D["Q"].astype(np.float32)
    savemat("ramp_tiers.mat", dict(
        tiers=np.array(tiers.TIERS, float), channels=np.array(tiers.CHANNELS, dtype=object),
        wake_min=tiers.WAKE, bed_min=tiers.BED, **D,
        dims="mu[tier,daytype(1 wd,2 we),channel,minute] W; Q[tier,daytype,channel,bin15,quantile]; "
             "Emean[tier,daytype,channel] kWh/day; tau,Esd,hsd[tier,channel]; "
             "light_Q[tier,quantile] on-fraction; light_tau, light_mean, light_sd[tier]; "
             "light_P[tier] installed lighting W; time axis local clock"), do_compression=True)
    print("wrote ramp_tiers.mat")


if __name__ == "__main__":
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 270) if sys.argv[1] == "run" else assemble()
