function D = village_demand(S, cfg, Tamb)
%VILLAGE_DEMAND Electricity demand of a village of N households plus infrastructure.
%   D = village_demand(S, cfg, Tamb)
%
%   S     load('ramp_tiers.mat')
%   cfg   village_config(site), edited as needed
%   Tamb  [nd*1440 x 1] ambient temperature [C], 1-min steps, LOCAL CLOCK TIME
%         (your temperature generator's output passed through solar_to_clock).
%         Its length sets the number of days nd, starting at cfg.start_date.
%
%   D     struct:
%     .comp        components [W], single, [nd*1440 x 11], columns named in .names
%     .names       lighting phone cooking other base refrigeration fans ac heating pump streetlight
%     .total       total demand [W]
%     .critical    sum of the components listed in cfg.critical
%     .deferrable  total - critical
%     .offset_min  clock minus solar time per minute (to align with solar-time PV)
%     .hh          table-like struct of households: tier, intensity, owned devices
%     .n_tier      households per tier;  .gate  climate gates applied
%
%   Call rng(k) first for a reproducible realisation k. Set cfg.hh_seed to keep the
%   same households across realisations (see the household block).

Tamb = double(Tamb(:)); nT = numel(Tamb); nd = nT / 1440;
assert(nd == round(nd), 'Tamb must cover whole days (multiple of 1440 minutes)');
names = {'lighting','phone','cooking','other','base','refrigeration','fans','ac','heating','pump','streetlight'};
C = zeros(nT, numel(names), 'single');  col = @(n) find(strcmp(names, n));

% ---------------------------------------------------------------- calendar and darkness
d0 = datenum(cfg.start_date);  dn = d0 + (0:nd-1)';
dv = datevec(dn);  doy = dn - datenum(dv(:,1), 1, 1) + 1;
wd = weekday(dn);  daytype = double(wd == 1 | wd == 7);
[Mda, off] = dark_awake_mask(cfg.lat, cfg.lon, cfg.utc, cfg.dst, doy, S.wake_min, S.bed_min);
Mdark      = dark_awake_mask(cfg.lat, cfg.lon, cfg.utc, cfg.dst, doy, 0, 1440);

% ---------------------------------------------------------------- climate
Tfree = lowpass(Tamb, cfg.indoor.tau_h * 60) + cfg.indoor.gain_K;    % unconditioned indoor
Tday   = mean(reshape(Tamb, 1440, nd), 1)';
Tinmax = max(reshape(Tfree, 1440, nd), [], 1)';
gate.cool = ~cfg.climate_gate || mean(Tinmax > cfg.fan.T_on_mean) > 0.10;
gate.heat = ~cfg.climate_gate || mean(Tday < cfg.heating.T_bal) > 0.10;
Tin_fridge = Tfree;
if gate.heat, Tin_fridge = max(Tin_fridge, cfg.indoor.T_heated); end

% ---------------------------------------------------------------- households
n_k = alloc(cfg.N, cfg.tier_share);
tier = repelem((1:5)', n_k(:));  N = numel(tier);
sig = cfg.intensity_sigma;
hh.tier = tier;
% With cfg.hh_seed set, the households themselves (intensity, ownership, fan thresholds,
% AC and heat-loss coefficients) are drawn from that seed, separately from the random
% stream of the run, so the same village returns in every simulated year while weather,
% occupancy and behaviour vary. Without it, everything comes from the run's stream.
fixed_hh = isfield(cfg, 'hh_seed') && ~isempty(cfg.hh_seed);
if fixed_hh, st_run = rng;  rng(cfg.hh_seed); end
hh.intensity = exp(sig * randn(N, 1) - sig^2 / 2);
own = @(p, g) (rand(N, 1) < p(tier)') & g;
hh.fridge  = own(cfg.own.fridge,  true);
hh.freezer = own(cfg.own.freezer, true);
hh.fan     = own(cfg.own.fan,     gate.cool);
hh.ac      = own(cfg.own.ac,      gate.cool);
hh.heating = own(cfg.own.heating, gate.heat);
if fixed_hh                                         % per-household parameters, all N
    thr_all = cfg.fan.T_on_mean + cfg.fan.T_on_sd * randn(N, 1);
    UA_all  = cfg.ac.UA_W_per_K * exp(cfg.ac.UA_cv * randn(N, 1) - cfg.ac.UA_cv^2 / 2);
    H_all   = cfg.heating.H_W_per_K * exp(cfg.heating.H_cv * randn(N, 1) - cfg.heating.H_cv^2 / 2);
    rng(st_run);                                    % back to the run's own stream
end
home = true(N, nd);                                   % occupancy: two-state chain per day
state = rand(N, 1) < cfg.p_return / (cfg.p_return + cfg.p_leave);
for d = 1:nd
    r = rand(N, 1);
    state = (state & r >= cfg.p_leave) | (~state & r < cfg.p_return);
    home(:, d) = state;
end
W = hh.intensity .* home;                             % [N x nd] behavioural weight

% ---------------------------------------------------------------- behaviour (RAMP layer)
for k = 1:5
    idx = find(tier == k);  if isempty(idx), continue; end
    if numel(idx) <= cfg.n_exact                      % exact: one surrogate per household
        for i = idx'
            L = household_surrogate(S, k, daytype, Mda);
            w = repelem(W(i, :)', 1440);
            C(:, 1:4) = C(:, 1:4) + single(w .* L);
        end
    else                                              % aggregate: Gaussian, same mean, variance, tau
        W1 = repelem(sum(W(idx, :), 1)', 1440);       % sum of weights
        W2 = repelem(sum(W(idx, :).^2, 1)', 1440);    % sum of squared weights
        W2d = sum(W(idx, :).^2, 1);                   % [1 x nd]
        for c = 1:3
            [m, v] = channel_moments(S, k, c, daytype);
            if all(m == 0), continue; end
            noise = sqrt(W2 .* v) .* ar1(nT, S.tau(k, c));
            Es = double(S.Esd(k, c)) * 60e3;          % daily-energy sd of one household [W min]
            noise = fix_daily_energy(noise, m, sqrt(W2d) * Es);
            C(:, c + 1) = C(:, c + 1) + single(max(W1 .* m + noise, 0));
        end
        qf = double(S.light_Q(k, :));  wq = [0.5 ones(1, numel(qf) - 2) 0.5] / (numel(qf) - 1);
        mf = sum(wq .* qf);  vf = sum(wq .* (qf - mf).^2);  P = double(S.light_P(k));
        shape = P * Mda;                              % lighting mean shape per unit weight / mf
        noise = sqrt(W2 * vf) .* P .* ar1(nT, S.light_tau(k)) .* Mda;
        dark = sum(reshape(Mda, 1440, nd), 1);        % dark-awake minutes per day
        noise = fix_daily_energy(noise, shape, sqrt(W2d) .* double(S.light_sd(k)) * P .* dark);
        C(:, 1) = C(:, 1) + single(max(W1 * mf .* shape + noise, 0));
    end
end

% ---------------------------------------------------------------- base load
C(:, col('base')) = sum(cfg.base_W(tier));

% ---------------------------------------------------------------- refrigeration
t = (0:nT-1)';
R = zeros(nT, 1);
for dev = {'fridge', 'freezer'}
    p = cfg.(dev{1});  owners = find(hh.(dev{1}));  if isempty(owners), continue; end
    D0 = p.E_kWh_yr * 1000 / (8760 * p.P_W);          % duty cycle at 20 C
    duty = min(max(D0 * (1 + p.k_per_K * (Tin_fridge - 20)), 0.02), 1);
    nx = min(numel(owners), cfg.n_exact);             % first nx cycle explicitly
    for j = 1:nx
        ph = mod(rand + t / p.period_min, 1);
        R = R + p.P_W * (ph < duty);
    end
    R = R + (numel(owners) - nx) * p.P_W * duty;      % the rest: their mean
end
C(:, col('refrigeration')) = R;

% ---------------------------------------------------------------- fans (while home, day and night)
owners = find(hh.fan);
if ~isempty(owners)
    if fixed_hh, thr = thr_all(owners);
    else, thr = cfg.fan.T_on_mean + cfg.fan.T_on_sd * randn(numel(owners), 1); end
    hh.fan_thr = nan(N, 1);  hh.fan_thr(owners) = thr;
    pw  = cfg.fan.P_W * cfg.fan.n(tier(owners))';
    F = zeros(nT, 1);
    for d = 1:nd
        s = (d-1)*1440 + (1:1440);  h = home(owners, d);
        if ~any(h), continue; end
        [ts, o] = sort(thr(h));  pp = pw(h);  cp = [0; cumsum(pp(o))];  % power of fans below T
        [~, b] = histc(Tfree(s), [-Inf; ts; Inf]);
        F(s) = cp(b);
    end
    C(:, col('fans')) = F;
end

% ---------------------------------------------------------------- air conditioning
owners = find(hh.ac);
if ~isempty(owners)
    if fixed_hh, UA = UA_all(owners);
    else, UA = cfg.ac.UA_W_per_K * exp(cfg.ac.UA_cv * randn(numel(owners), 1) - cfg.ac.UA_cv^2 / 2); end
    hh.UA = nan(N, 1);  hh.UA(owners) = UA;
    eer = max(cfg.ac.eer_ref - cfg.ac.eer_slope * (Tamb - 27), 1.5);
    x = max(Tfree - cfg.ac.T_set, 0) ./ eer;          % W per (W/K) of UA
    A = zeros(nT, 1);
    for d = 1:nd
        s = (d-1)*1440 + (1:1440);  h = home(owners, d);
        if any(h), A(s) = capped_sum(sort(UA(h)), x(s), cfg.ac.P_max_W); end
    end
    C(:, col('ac')) = A;
end

% ---------------------------------------------------------------- space heating (heat pump + resistive backup)
owners = find(hh.heating);
if ~isempty(owners)
    if fixed_hh, Hraw = H_all(owners);
    else, Hraw = cfg.heating.H_W_per_K * exp(cfg.heating.H_cv * randn(numel(owners), 1) - cfg.heating.H_cv^2 / 2); end
    hh.H = nan(N, 1);  hh.H(owners) = Hraw;  Hh = sort(Hraw);
    q  = max(cfg.heating.T_bal - lowpass(Tamb, cfg.heating.tau_h * 60), 0);   % K of heat demand
    cop = max(cfg.heating.cop0 + cfg.heating.cop_slope * Tamb, cfg.heating.cop_min);
    Pm = cfg.heating.P_max_W;
    hp = capped_sum(Hh, q ./ cop, Pm);                       % sum_i min(H_i q/COP, Pm)
    backup = sum(Hh) * q - capped_sum(Hh, q, Pm * cop);      % sum_i max(H_i q - Pm*COP, 0)
    C(:, col('heating')) = hp + max(backup, 0);
end

% ---------------------------------------------------------------- infrastructure
m = mod(t, 1440);
C(:, col('pump')) = cfg.pump.P_W * (m >= cfg.pump.start_h * 60 & m < (cfg.pump.start_h + cfg.pump.hours) * 60);
C(:, col('streetlight')) = cfg.streetlight.n * cfg.streetlight.P_W * Mdark;

% ---------------------------------------------------------------- expected mean per household
% Each household's expected mean power [W] from its own parameters (tier, intensity,
% time at home, owned devices) and the temperature series. Used for N_eff (Eq. neff)
% and the energy skew; infrastructure is not a household and is excluded.
hf = mean(home, 2);  Mf = mean(Mda);  mu_hh = zeros(N, 1);
for k = 1:5
    s_k = tier == k;  if ~any(s_k), continue; end
    e = 0;  for dt = 0:1, e = e + mean(daytype == dt) * sum(S.Emean(k, dt + 1, :)); end   % kWh/day
    mu_hh(s_k) = hh.intensity(s_k) .* hf(s_k) .* (e * 1000 / 24 + double(S.light_P(k)) * S.light_mean(k) * Mf) ...
                 + cfg.base_W(k);
end
for dev = {'fridge', 'freezer'}
    p = cfg.(dev{1});  D0 = p.E_kWh_yr * 1000 / (8760 * p.P_W);
    duty = min(max(D0 * (1 + p.k_per_K * (Tin_fridge - 20)), 0.02), 1);
    mu_hh(hh.(dev{1})) = mu_hh(hh.(dev{1})) + p.P_W * mean(duty);
end
TfD = reshape(Tfree, 1440, nd);
for i = find(hh.fan)'
    mu_hh(i) = mu_hh(i) + cfg.fan.P_W * cfg.fan.n(tier(i)) * mean(mean(TfD > hh.fan_thr(i), 1) .* home(i, :));
end
if any(hh.ac)
    eer = max(cfg.ac.eer_ref - cfg.ac.eer_slope * (Tamb - 27), 1.5);  xa = max(Tfree - cfg.ac.T_set, 0) ./ eer;
    for i = find(hh.ac)'
        mu_hh(i) = mu_hh(i) + mean(mean(reshape(min(hh.UA(i) * xa, cfg.ac.P_max_W), 1440, nd), 1) .* home(i, :));
    end
end
if any(hh.heating)
    q = max(cfg.heating.T_bal - lowpass(Tamb, cfg.heating.tau_h * 60), 0);
    cop = max(cfg.heating.cop0 + cfg.heating.cop_slope * Tamb, cfg.heating.cop_min);  Pm = cfg.heating.P_max_W;
    for i = find(hh.heating)'
        Q = hh.H(i) * q;
        mu_hh(i) = mu_hh(i) + mean(min(Q ./ cop, Pm) + max(Q - Pm * cop, 0));
    end
end
hh.mean_W = mu_hh;
srt = sort(mu_hh, 'descend');
D.Neff = sum(mu_hh)^2 / sum(mu_hh.^2);                     % Eq. (neff)
D.share_half = find(cumsum(srt) >= 0.5 * sum(srt), 1) / N;  % share of households using half the energy

% ---------------------------------------------------------------- output
D.names = names;  D.comp = C;
D.total = sum(double(C), 2);
crit = ismember(names, cfg.critical);
D.critical = sum(double(C(:, crit)), 2);
D.deferrable = D.total - D.critical;
D.offset_min = off;  D.hh = hh;  D.home = home;  D.n_tier = n_k;  D.gate = gate;
D.doy = doy;  D.daytype = daytype;
end

% ======================================================================== helpers
function n = alloc(N, share)                 % integer counts, largest remainder
share = share(:)' / sum(share);  raw = N * share;  n = floor(raw);
[~, o] = sort(raw - n, 'descend');  k = N - sum(n);  n(o(1:k)) = n(o(1:k)) + 1;
end

function y = lowpass(x, tau)                 % first order, time constant tau [min]
a = 1 - exp(-1 / tau);
y = filter(a, [1, -(1 - a)], x, (1 - a) * x(1));
end

function x = ar1(n, tau)                     % unit-variance AR(1), stationary start
phi = exp(-1 / max(double(tau), 1e-6));
x = filter(sqrt(1 - phi^2), [1, -phi], randn(n, 1), phi * randn);
end

function s = capped_sum(Hs, x, cap)
% s(t) = sum_i min(Hs(i) * x(t), cap(t)) for sorted Hs >= 0, vectorised over t.
x = x(:);  cap = cap(:) .* ones(size(x));  n = numel(Hs);  cs = [0; cumsum(Hs(:))];
lim = cap ./ max(x, eps);                    % households with H >= lim are capped
lim(x <= 0) = 0;  lim = min(lim, realmax);
[~, b] = histc(lim, [-Inf; Hs(:); Inf]);     % b-1 = number of H below lim
nb = b - 1;
s = x .* cs(nb + 1) + cap .* (n - nb);
s(x <= 0) = 0;
end

function n = fix_daily_energy(n, shape, sdE)
% Replace the daily energy fluctuation of noise n by one with standard deviation sdE
% [W min per day], distributed over the day in proportion to the mean shape.
nd = numel(n) / 1440;  N = reshape(n, 1440, nd);  M = reshape(shape, 1440, nd);
sm = sum(M, 1);  ok = sm > 0;
coef = zeros(1, nd);  coef(ok) = (sum(N(:, ok), 1) - sdE(ok) .* randn(1, sum(ok))) ./ sm(ok);
N = N - M .* coef;
n = N(:);
end

function [m, v] = channel_moments(S, k, c, daytype)
% Per-minute mean and variance of one household's load, from mu and the quantile table.
nd = numel(daytype);  nq = size(S.Q, 5);
w = [0.5 ones(1, nq - 2) 0.5] / (nq - 1);    % trapezoid weights over percentiles
m = zeros(1440, nd);  v = zeros(1440, nd);
for dt = 0:1
    Qb = reshape(double(S.Q(k, dt + 1, c, :, :)), 96, nq);
    mb = Qb * w';  vb = ((Qb - mb).^2) * w';
    mu = double(squeeze(S.mu(k, dt + 1, c, :)));
    sel = daytype == dt;
    m(:, sel) = repmat(mu, 1, sum(sel));
    v(:, sel) = repmat(repelem(vb, 15), 1, sum(sel));
end
m = m(:);  v = v(:);
end
