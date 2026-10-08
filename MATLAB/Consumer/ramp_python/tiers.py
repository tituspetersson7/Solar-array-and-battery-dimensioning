"""
Universal household appliance catalogues for MTF tiers 1-5 (Bhatia & Angelou 2015).

A tier is defined by what the household owns, not by where it is: a tier-3
household is the same in Dodoma and in Malmo. Everything site-dependent is
modelled in the MATLAB layer instead:
    - lighting timing (darkness from the solar model); RAMP supplies only the
      share of installed lighting that is on while it is dark and people are awake
    - refrigeration, fans, air conditioning, space heating (climate driven)
    - base/standby load, community infrastructure

Channels produced by RAMP (order matters):
    phone   : phone charging / communication       (essential)
    cooking : all cooking appliances
    other   : entertainment, laundry, hot water, small appliances
plus the lighting on-fraction statistics.

All numbers are PROVISIONAL design assumptions. Times are local clock minutes.
"""
H = lambda h, m=0: h * 60 + m
CHANNELS = ["phone", "cooking", "other"]
WAKE, BED = H(6, 30), H(23)            # awake hours, used by MATLAB for lighting

# lighting per tier: (light points, W per point, share of dark-awake time each is on)
LIGHTING = {1: (2, 3, 0.60), 2: (4, 5, 0.60), 3: (6, 7, 0.65), 4: (8, 8, 0.70), 5: (12, 8, 0.75)}


def A(name, ch, number, power, windows, func_time, occasional=1.0, func_cycle=5,
      var_time=0.2, var_w=0.15, wd_we=2):
    return dict(name=name, channel=ch, number=number, power=power, windows=windows,
                func_time=func_time, occasional=occasional, func_cycle=func_cycle,
                var_time=var_time, var_w=var_w, wd_we=wd_we)


def phone(n, ft):
    return A("phone", "phone", n, 5, [[H(17), H(24)]], ft, 1.0, 30)


def radio(p, occ):
    return A("radio", "other", 1, p, [[H(6), H(8)], [H(18), H(22)]], 120, occ, 20)


def catalogue(tier):
    if tier == 1:          # >= 3 W, >= 12 Wh/day: task lighting, phone charging
        return [phone(1, 120), radio(4, 0.8)]
    if tier == 2:          # >= 50 W, >= 0.2 kWh/day: + general lighting, TV, fan (fan in MATLAB)
        return [phone(2, 150), radio(8, 0.7),
                A("tv", "other", 1, 40, [[H(12), H(14)], [H(18), H(23)]], 180, 0.9, 20)]
    if tier == 3:          # >= 200 W, >= 1 kWh/day: + medium loads (fridge in MATLAB)
        return [phone(3, 180), radio(10, 0.6),
                A("tv", "other", 1, 60, [[H(12), H(14)], [H(18), H(23)]], 240, 0.95, 20),
                A("laptop", "other", 1, 50, [[H(19), H(23)]], 120, 0.5, 20),
                A("blender", "cooking", 1, 300, [[H(7), H(8)], [H(18), H(19, 30)]], 10, 0.3, 2)]
    if tier == 4:          # >= 800 W, >= 3.4 kWh/day: + high loads
        return [phone(4, 240), radio(10, 0.5),
                A("tv", "other", 1, 100, [[H(12), H(14)], [H(18), H(23)]], 300, 0.95, 20),
                A("laptop", "other", 1, 60, [[H(10), H(23)]], 180, 0.6, 20),
                A("rice_cooker", "cooking", 1, 700, [[H(11, 30), H(13)], [H(18), H(19, 30)]], 40, 0.6, 20),
                A("microwave", "cooking", 1, 900, [[H(7), H(8)], [H(12), H(13)], [H(18, 30), H(20)]], 10, 0.5, 2),
                A("iron", "other", 1, 1000, [[H(8), H(11)], [H(16), H(19)]], 20, 0.35, 5),
                A("washing_machine", "other", 1, 500, [[H(8), H(20)]], 60, 0.3, 60, 0.1)]
    if tier == 5:          # >= 2 kW, >= 8.2 kWh/day: + very high loads (AC, space heating in MATLAB)
        return [phone(5, 240), radio(10, 0.4),
                A("tv_wd", "other", 1, 100, [[H(17), H(23, 30)]], 180, 0.95, 20, wd_we=0),
                A("tv_we", "other", 1, 100, [[H(10), H(15)], [H(17), H(23, 30)]], 300, 0.95, 20, wd_we=1),
                A("tv2", "other", 1, 100, [[H(18), H(23)]], 120, 0.5, 20),
                A("computer", "other", 2, 60, [[H(16, 30), H(23)]], 180, 0.8, 20),
                A("cooker", "cooking", 1, 2000, [[H(16, 30), H(19, 30)]], 45, 0.85, 10),
                A("cooker_lunch_we", "cooking", 1, 2000, [[H(11, 30), H(13, 30)]], 30, 0.6, 10, wd_we=1),
                A("kettle", "cooking", 1, 2000, [[H(6, 30), H(8)], [H(15), H(22)]], 8, 0.9, 3),
                A("coffee_maker", "cooking", 1, 1000, [[H(6, 30), H(9)]], 10, 0.8, 5),
                A("microwave", "cooking", 1, 900, [[H(11, 30), H(13)], [H(17), H(20)]], 8, 0.6, 2),
                A("dishwasher", "other", 1, 700, [[H(19), H(23)]], 75, 0.5, 75, 0.1),
                A("washing_machine", "other", 1, 500, [[H(8), H(21)]], 90, 0.3, 90, 0.1),
                A("iron", "other", 1, 1000, [[H(8), H(11)], [H(16), H(19)]], 20, 0.3, 5),
                A("hair_dryer", "other", 1, 1500, [[H(6, 30), H(8)]], 8, 0.4, 3),
                A("vacuum", "other", 1, 1000, [[H(10), H(20)]], 20, 0.2, 10),
                A("water_heater", "other", 1, 2000, [[H(5, 30), H(7, 30)], [H(19), H(22)]], 50, 0.9, 10)]
    raise ValueError(tier)


def lighting_reference(tier):
    """Lighting in a fixed reference dark window, used only to measure the on-fraction
    statistics. MATLAB applies them to the real dark-and-awake minutes of each site."""
    n, p, frac = LIGHTING[tier]
    win = [H(17), H(23)]
    return [A("lighting", "light", n, p, [win], int(frac * (win[1] - win[0])), 1.0, 10, 0.2, 0.02)]


TIERS = [1, 2, 3, 4, 5]
