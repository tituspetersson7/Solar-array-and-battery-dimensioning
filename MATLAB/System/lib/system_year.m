function Y = system_year(C, nd, seed, slow_layer)
%SYSTEM_YEAR  One realisation: weather and PV in solar time, moved to clock time,
%   and village demand driven by the same temperature.
%   Y = system_year(C, nd, seed, slow_layer)
%   C           from system_setup
%   nd          days to simulate, from C.cfg.start_date
%   seed        realisation number; every generator gets its own seed stream from it
%   slow_layer  true: each day its own kbar (gen_kbar_series); false: monthly kbar
%   Y           .P1 [W per kWp], .G, .Gc, .Wspd, .T_amb, .T_cell (all clock time),
%               .Dm (village_demand output), .kbar_day, .mon, .doy (per day)
if nargin < 4 || isempty(slow_layer), slow_layer = true; end
site = C.site;  M = C.M;  D = C.D;  p = C.p;  cfg = C.cfg;

dn  = datenum(cfg.start_date) + (0:nd-1)';
dv  = datevec(dn);
doy = dn - datenum(dv(:,1), 1, 1) + 1;
nclim = min(doy, 365);                 % climatology has 365 days
mon = dv(:, 2);
nT  = nd * 1440;
t_s = (0 : 1/60 : 24 - 1/60)';

% separate seed streams, so no two generators share random numbers
% 1e4 per realisation: days use 10*d + k <= 3662, the series 9000-9002. rng takes
% seeds below 2^32, so seed may go up to about 429 000.
seed_day  = @(d, k) seed * 1e4 + 10 * d + k;   % k: 1 wind, 2 clouds
seed_temp = seed * 1e4 + 9000;
seed_dem  = seed * 1e4 + 9001;
seed_kbar = seed * 1e4 + 9002;
if seed_kbar >= 2^32, error('system_year: seed %d too large (rng needs seeds below 2^32)', seed); end

% ---------------------------------------------------------------- weather, SOLAR time
T_amb = gen_temp_series(D, nclim, C.temp_phi, seed_temp);       % continuous, persistent
if slow_layer
    kbar_day = gen_kbar_series(D, site.lat, p, nclim, seed_kbar);
else
    kbar_day = C.kbar_month(mon);
end
[G, Gc, Wspd, T_cell] = deal(zeros(nT, 1));
for d = 1:nd
    s = (d-1)*1440 + (1:1440);
    n = nclim(d);
    if slow_layer
        [Wst, mu, sigma] = hs_states_safe(kbar_day(d));
    else
        [Wst, mu, sigma] = hs_states(kbar_day(d));
    end
    gc = clearsky(t_s, n, site.lat, p);
    w  = gen_wind_day(D, n, t_s, seed_day(d, 1));
    Ts = min(max(M.T_ref * M.W_ref ./ w, M.T_smooth_min), M.T_smooth_max);
    g  = gen_cloud_day(gc, Wst, mu, sigma, Ts, seed_day(d, 2));
    Gc(s) = gc;  G(s) = g;  Wspd(s) = w;
    T_cell(s) = cell_temperature(T_amb(s), g, w, M.NOCT);
end
P1 = 1000 * pv_power(G, T_cell, 1, M);  % W per kWp, solar time (pv_power returns kW)

% ---------------------------------------------------------------- SOLAR -> CLOCK time
[~, off] = dark_awake_mask(cfg.lat, cfg.lon, cfg.utc, cfg.dst, doy, C.R.wake_min, C.R.bed_min);
Y.G      = solar_to_clock(G, off);
Y.Gc     = solar_to_clock(Gc, off);
Y.Wspd   = solar_to_clock(Wspd, off);
Y.T_amb  = solar_to_clock(T_amb, off);
Y.T_cell = solar_to_clock(T_cell, off);
Y.P1     = solar_to_clock(P1, off);

% ---------------------------------------------------------------- demand, same weather
rng(seed_dem);
Y.Dm = village_demand(C.R, cfg, Y.T_amb);
Y.kbar_day = kbar_day;  Y.mon = mon;  Y.doy = doy;  Y.nd = nd;  Y.seed = seed;
end
