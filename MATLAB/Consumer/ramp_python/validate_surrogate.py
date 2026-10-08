"""
VALIDATE_SURROGATE  Does the fast MATLAB imitation of RAMP behave like RAMP?

MATLAB never runs RAMP. It generates households from statistics of RAMP output
(ramp_tiers.mat), using the surrogate. This script checks that imitation against
FRESH RAMP households, generated with random seeds never used to build it.

For tiers 2, 3 and 5 and villages of 1, 3, 10, 30 and 100 households (60 days each)
it compares, RAMP against surrogate:
  1. how much demand wiggles around its normal daily pattern
     (relative spread at minute, hour and day resolution),
  2. how that wiggle shrinks as households are added (should be N^-1/2 in both),
  3. peak load (99.9th percentile relative to the mean),
  4. energy per household and day,
  5. lighting: share of installed lamps on while dark and awake.

Run from Consumer/ramp_python/ in the RAMP environment (reads ../data/ramp_tiers.mat):
    python validate_surrogate.py            # full run, a few minutes
    python validate_surrogate.py --quick    # small run, to check it works
Output: val_surrogate_spread.pdf, val_surrogate_peaks.pdf, printed deviations.
"""
import sys
import numpy as np
from multiprocessing import Pool
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import os
from scipy.io import loadmat
import ramp_engine
from surrogate import simulate_channel, lighting_sim

MAT = next((f for f in ("../data/ramp_tiers.mat", "ramp_tiers.mat") if os.path.exists(f)), None)
if MAT is None:
    sys.exit("ramp_tiers.mat not found (looked in ../data/ and here)")


def tier_stats(t):
    """Statistics of one tier from ramp_tiers.mat, in the layout the surrogate expects."""
    M = loadmat(MAT, squeeze_me=True)
    k = list(np.atleast_1d(M["tiers"]).astype(int)).index(t)
    g = lambda name: np.asarray(M[name])[k]
    return {"Q": g("Q"), "tau": g("tau"), "Emean": g("Emean"), "Esd": g("Esd"),
            "light_Q": g("light_Q"), "light_tau": g("light_tau"), "light_mean": g("light_mean"),
            "light_sd": g("light_sd"), "light_P": g("light_P")}

TIERS = [2, 3, 5]
QUICK = "--quick" in sys.argv
NS, D = ([1, 3, 10], 20) if QUICK else ([1, 3, 10, 30, 100], 60)


def stats(X, dt):
    """Spread about the day-type mean curve at 1 min, 1 h, 1 day; peak/mean; kWh/day."""
    M = X.copy()
    for t in (0, 1):
        M[dt == t] = X[dt == t].mean(0)
    dev, m = X - M, X.mean()
    return [dev.std() / m,
            dev.reshape(len(X), 24, 60).mean(2).std() / m,
            dev.mean(1).std() / m,
            np.quantile(X, 0.999) / m,
            X.sum(1).mean() / 6e4]


def one_tier(t):
    it = tier_stats(t)
    rng = np.random.default_rng(4242 + t)
    R, S = [], []
    for N in NS:
        # RAMP: N households x D days, fresh seeds
        need = N * D
        parts = [ramp_engine.household_days(t, 364, seed=90_000_000 + 7919 * k + t)
                 for k in range(-(-need // 364))]
        X = np.concatenate([p[0].sum(0) for p in parts])[:need].reshape(N, D, 1440).sum(0)
        dt = np.concatenate([p[1] for p in parts])[:need].reshape(N, D)[0]
        R.append(stats(X, dt) + [N])
        # surrogate: N households x D days
        dts = np.array([1 if d % 7 >= 5 else 0 for d in range(D)])
        Y = np.zeros((D, 1440))
        for _ in range(N):
            for c in range(it["Q"].shape[1]):
                Y += simulate_channel([it["Q"][0, c], it["Q"][1, c]], dts, it["tau"][c], 0.0, rng,
                                      it["Emean"][:, c], it["Esd"][c])
        S.append(stats(Y, dts) + [N])
    # lighting: hourly share of lamps on inside the reference dark window
    L, _ = ramp_engine.lighting_days(t, 100 if QUICK else 400, seed=91_000_000 + t)
    F = L[:, 17 * 60 + 30:22 * 60 + 30] / it["light_P"]
    G = lighting_sim(it["light_Q"], float(it["light_tau"]), len(F), F.shape[1], rng,
                     float(it["light_mean"]), float(it["light_sd"]))
    hourly = lambda A: A.reshape(len(A), -1, 60).mean(2).ravel()
    return t, np.array(R), np.array(S), hourly(F), hourly(G)


def plots(res):
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10})
    C, lab = ["tab:blue", "tab:orange", "tab:green"], ["minute", "hour", "day"]
    # Figure 1: spread against N
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True)
    for ax, t in zip(axs, TIERS):
        R, S = res[t][0], res[t][1]; N = R[:, 5]
        for k in range(3):
            ax.loglog(N, R[:, k], "o-", color=C[k], ms=6, lw=1.2)
            ax.loglog(N, S[:, k], "x--", color=C[k], ms=7, lw=1)
        ax.loglog(N, R[0, 0] / np.sqrt(N), "k:", lw=1)
        ax.set_title(f"Tier {t}"); ax.set_xlabel("Households $N$"); ax.grid(alpha=.3, which="both")
    axs[0].set_ylabel("Relative spread about the mean curve")
    h = [Line2D([], [], color=C[k], lw=2, label=lab[k]) for k in range(3)] + \
        [Line2D([], [], color="grey", marker="o", ls="-", label="RAMP"),
         Line2D([], [], color="grey", marker="x", ls="--", label="surrogate"),
         Line2D([], [], color="k", ls=":", label="$N^{-1/2}$")]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig("val_surrogate_spread.pdf")
    # Figure 2: peaks and lighting
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
    for t, c in zip(TIERS, C):
        R, S = res[t][0], res[t][1]; N = R[:, 5]
        axs[0].semilogx(N, R[:, 3], "o-", color=c); axs[0].semilogx(N, S[:, 3], "x--", color=c)
        for v, ls in [(res[t][2], "-"), (res[t][3], "--")]:
            v = np.sort(v); axs[1].plot(v, np.linspace(0, 1, len(v)), ls, color=c)
    axs[0].set_xlabel("Households $N$"); axs[0].set_ylabel("99.9th-percentile load / mean")
    axs[0].set_title("Peak load"); axs[0].grid(alpha=.3, which="both")
    axs[1].set_xlabel("Hourly share of installed lighting on"); axs[1].set_ylabel("Cumulative probability")
    axs[1].set_title("Lighting while dark and awake"); axs[1].grid(alpha=.3)
    h = [Line2D([], [], color=c, lw=2, label=f"Tier {t}") for t, c in zip(TIERS, C)] + \
        [Line2D([], [], color="grey", ls="-", marker="o", label="RAMP"),
         Line2D([], [], color="grey", ls="--", marker="x", label="surrogate")]
    fig.legend(handles=h, loc="lower center", ncol=5, frameon=False)
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig("val_surrogate_peaks.pdf")


if __name__ == "__main__":
    with Pool(len(TIERS)) as p:
        out = p.map(one_tier, TIERS)
    res = {t: (R, S, F, G) for t, R, S, F, G in out}
    names = ["minute", "hour", "day", "peak"]
    print("Surrogate minus RAMP, in % of RAMP, for N =", NS)
    for t in TIERS:
        R, S = res[t][0], res[t][1]
        dev = 100 * (S[:, :4] / R[:, :4] - 1)
        print(f"\nTier {t}")
        for k, nm in enumerate(names):
            print(f"  {nm:7s}" + "".join(f"{x:+7.0f}" for x in dev[:, k]))
        e = 100 * (np.mean(S[:, 4] / S[:, 5]) / np.mean(R[:, 4] / R[:, 5]) - 1)
        print(f"  energy per household and day: {e:+.1f} %")
    plots(res)
    print("\nSaved val_surrogate_spread.pdf and val_surrogate_peaks.pdf")
