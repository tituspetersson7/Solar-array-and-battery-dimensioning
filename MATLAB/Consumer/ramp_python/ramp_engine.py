"""Run RAMP for single households and return per-channel minute traces."""
import random, datetime
import numpy as np
from ramp import User, UseCase
import tiers


def build_user(app_list):
    u = User(user_name="hh", num_users=1)
    for a in app_list:
        w = [np.array(x) for x in a["windows"]]
        kw = dict(name=a["name"], number=a["number"], power=a["power"], num_windows=len(w),
                  func_time=a["func_time"], time_fraction_random_variability=a["var_time"],
                  func_cycle=a["func_cycle"], occasional_use=a["occasional"],
                  wd_we_type=a["wd_we"], random_var_w=a["var_w"])
        for k, win in enumerate(w, 1):
            kw[f"window_{k}"] = win
        u.add_appliance(**kw)
    return u


def run_days(app_list, channels, n_days, seed):
    """n_days independent household-days. Returns X [len(channels), n_days, 1440] W
    and day type per day (0 weekday, 1 weekend)."""
    random.seed(seed); np.random.seed(seed)
    user = build_user(app_list)
    ch = np.array([channels.index(a["channel"]) for a in app_list])
    uc = UseCase(users=[user], date_start="2023-01-01"); uc.initialize(num_days=364)
    X = np.zeros((len(channels), n_days, 1440)); dtype = np.zeros(n_days, int)
    base = datetime.date(2023, 1, 1)
    for d in range(n_days):
        if d and d % 364 == 0:
            uc.peak_time_range = uc.calc_peak_time_range()
        day = base + datetime.timedelta(days=d % 364)
        dtype[d] = 1 if day.weekday() >= 5 else 0
        user.generate_single_load_profile(prof_i=d % 364, peak_time_range=uc.peak_time_range,
                                          day_type=dtype[d])
        for app, c in zip(user.App_list, ch):
            X[c, d] += np.where(app.daily_use < 0.01, 0.0, app.daily_use)
    return X, dtype


def household_days(tier, n_days, seed):
    return run_days(tiers.catalogue(tier), tiers.CHANNELS, n_days, seed)


def lighting_days(tier, n_days, seed):
    X, dt = run_days(tiers.lighting_reference(tier), ["light"], n_days, seed)
    return X[0], dt
