"""
Statistics extraction and the copula surrogate (Python reference implementation;
household_surrogate.m is the MATLAB port of `simulate`).

Surrogate for one household, independently per channel c (essential, cooking, other):
    latent_c(t) = sqrt(1-a_c) * f_c(t) + sqrt(a_c) * g_c(day)
    f_c : AR(1), unit variance, correlation time tau_c [min], continuous across days
    g_c : one N(0,1) draw per day (day-level component)
    load_c(t) = empirical RAMP quantile of that 15-min bin, month and day type,
                evaluated at Phi(latent_c(t))
Channels are generated independently: RAMP appliances are independent within a
household (measured cross-correlation ~0).
"""
import numpy as np
from scipy.signal import lfilter
from scipy.stats import norm

NQ, NB, MAXLAG = 101, 96, 240


def _dev(X, dtype):
    D = X.copy()
    for t in (0, 1):
        if (dtype == t).any():
            D[dtype == t] -= D[dtype == t].mean(0)
    return D


def quantile_table(X):                       # X [days,1440] -> [96,101]
    b = X.reshape(X.shape[0], NB, 15).transpose(1, 0, 2).reshape(NB, -1)
    return np.quantile(b, np.linspace(0, 1, NQ), axis=1).T


def within_day_acf(X, dtype):
    """ACF of deviations from the day-type mean curve, pairs within a day only."""
    D = _dev(X, dtype)
    F = np.fft.rfft(D, n=2048, axis=1)
    s = np.fft.irfft((F * F.conj()).real.sum(0), n=2048)[:MAXLAG + 1]
    s = s / (1440 - np.arange(MAXLAG + 1))
    return np.r_[1.0, np.zeros(MAXLAG)] if s[0] == 0 else s / s[0]


def daily_sd(X, dtype):
    """Std of daily energy [kWh] about the day-type mean, pooled."""
    E = X.sum(1) / 60e3
    r = np.concatenate([E[dtype == t] - E[dtype == t].mean() for t in (0, 1) if (dtype == t).any()])
    return r.std()


def block_sd(X, dtype, blk=60):
    """Relative spread of blk-minute block means about the day-type mean curve."""
    m = X.mean()
    return 0.0 if m == 0 else _dev(X, dtype).reshape(len(X), -1, blk).mean(2).std() / m


def corr_matrix(Xs, dtype):
    """Correlation between channels' deviations (empty channels -> 0 off-diagonal)."""
    D = np.array([_dev(X, dtype).ravel() for X in Xs])
    s = D.std(1); s[s == 0] = np.inf
    C = (D @ D.T / D.shape[1]) / np.outer(s, s)
    np.fill_diagonal(C, 1.0)
    return C


def _map(z, dtype, Qc):
    """Inverse empirical CDF per 15-min bin: latent z [nd,1440] -> load [nd,1440] W."""
    nd = z.shape[0]
    q = norm.cdf(z) * (NQ - 1)
    i = np.minimum(np.floor(q).astype(int), NQ - 2); w = q - i
    b = np.broadcast_to(np.repeat(np.arange(NB), 15), (nd, 1440))
    X = np.empty((nd, 1440))
    for t in (0, 1):
        m = dtype == t
        if m.any():
            T = Qc[t]
            X[m] = T[b[m], i[m]] * (1 - w[m]) + T[b[m], i[m] + 1] * w[m]
    return X


def simulate_channel(Qc, dtype, tau, a, rng, Em=None, Es=None, iters=14):
    """Qc: [2 daytypes] quantile tables [96,101]. Returns [ndays,1440] in W.
    Latent: AR(1) with correlation time tau (+ optional day constant with share a),
    mapped through the RAMP quantile table of each 15-min bin.
    If Em ([2] kWh/day per day type) and Es (kWh/day) are given, each day's latent is
    shifted by a constant (bisection) so that the day's energy equals a draw from
    N(Em, Es^2) truncated at zero. The shift keeps every value inside RAMP's empirical
    range, so the within-day shape comes from the copula and the day total from RAMP."""
    nd = len(dtype); nT = nd * 1440
    phi = np.exp(-1.0 / max(tau, 1e-6))
    f = lfilter([np.sqrt(1 - phi * phi)], [1, -phi], rng.standard_normal(nT))
    z = (np.sqrt(1 - a) * f + np.sqrt(a) * np.repeat(rng.standard_normal(nd), 1440)).reshape(nd, 1440)
    if Em is None:
        return _map(z, dtype, Qc)
    mean_d = np.asarray(Em, float)[dtype]
    target = np.maximum(mean_d + Es * rng.standard_normal(nd), 0.0)
    lo, hi = np.full(nd, -4.0), np.full(nd, 4.0)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        E = _map(z + mid[:, None], dtype, Qc).sum(1) / 60e3
        up = E < target
        lo = np.where(up, mid, lo); hi = np.where(up, hi, mid)
    return _map(z + (0.5 * (lo + hi))[:, None], dtype, Qc)


TAUS = np.array([2, 4, 6, 8, 11, 15, 20, 26, 34, 45, 60, 80, 110, 150], float)


def calibrate_channel(Qc, hsd_t, Em, Es, dtype_sim, rng_seed=0):
    """1-D search for tau so that the surrogate, with daily-energy rescaling, reproduces
    RAMP's hourly-block spread. Daily spread is matched by construction via the
    rescaling; the minute-scale distribution by the quantile mapping."""
    if hsd_t == 0:
        return 1.0
    best, arg = np.inf, 1.0
    for T in TAUS:
        X = simulate_channel(Qc, dtype_sim, T, 0.0, np.random.default_rng(rng_seed), Em, Es)
        c = abs(block_sd(X, dtype_sim) - hsd_t)
        if c < best:
            best, arg = c, float(T)
    return arg


# ----------------------------------------------------------------- lighting (stationary)
def _ar1(n, tau, rng):
    phi = np.exp(-1.0 / max(tau, 1e-6))
    return lfilter([np.sqrt(1 - phi * phi)], [1, -phi], rng.standard_normal(n))


def lighting_sim(Qf, tau, n_days, win, rng, m=None, s=None, iters=14):
    """Stationary on-fraction over a dark window of `win` minutes per day. Latent AR(1)
    mapped through quantiles Qf; if m, s given, each day's latent is shifted so the
    day's mean fraction equals a draw from N(m, s^2) clipped to [0, 1]."""
    z = _ar1(n_days * win, tau, rng).reshape(n_days, win)
    grid = np.linspace(0, 1, len(Qf))
    f = lambda Z: np.interp(norm.cdf(Z), grid, Qf)
    if m is None:
        return f(z)
    target = np.clip(m + s * rng.standard_normal(n_days), 0, 1)
    lo, hi = np.full(n_days, -4.0), np.full(n_days, 4.0)
    for _ in range(iters):
        mid = 0.5 * (lo + hi); up = f(z + mid[:, None]).mean(1) < target
        lo = np.where(up, mid, lo); hi = np.where(up, hi, mid)
    return f(z + (0.5 * (lo + hi))[:, None])


def fit_lighting(F, rng_seed=0):
    """F [days, win]: RAMP on-fraction inside the reference dark window."""
    Qf = np.quantile(F, np.linspace(0, 1, NQ))
    m, s = F.mean(), F.mean(1).std()
    hsd_t = F.reshape(len(F), -1, 60).mean(2).std()
    best, tau = np.inf, 1.0
    for T in TAUS:
        G = lighting_sim(Qf, T, 200, F.shape[1], np.random.default_rng(rng_seed), m, s)
        c = abs(G.reshape(200, -1, 60).mean(2).std() - hsd_t)
        if c < best:
            best, tau = c, float(T)
    return dict(Q=Qf, tau=tau, mean=m, sd=s, hsd=hsd_t)
