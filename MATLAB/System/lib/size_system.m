function Z = size_system(C, S)
%SIZE_SYSTEM  Array and battery dimensioned together, from a bank of simulated years.
%   Z = size_system(C, S)
%   C   from system_setup, with C.cfg.hh_seed set (the same village every year)
%   S   settings, all optional (defaults in brackets):
%     .n_years     simulated years [200]
%     .year_start  start of each simulated year [2023 7 1]
%     .eta_rt      round-trip efficiency, eta_c = eta_d = sqrt(eta_rt) [0.90]
%     .DOD         usable share of the nominal capacity [0.90]
%     .c_rate      charging limit per kWh of nominal capacity [0.5 kW/kWh]
%     .slow_layer  as in system_year [true]
%     .p_design    share of years the battery must cover [0.99]
%     .p_list      shares tabulated on the curve [0.90 0.95 0.99]
%     .fit         'empirical' | 'gumbel' | 'lognormal' | 'normal' ['empirical']
%     .N_design    design rule: days per year on which the array may fail to refill one
%                  night from an empty battery [5]
%     .N_list      values of N tabulated [1 2 5 10 20]
%     .factors     arrays on the curve, as multiples of R0 [1.0:0.1:4.0]
%     .n_workers   parallel workers for generating the years [0]
%     .nboot       resamples for the standard error [500]
%     .seed0       system_year seeds seed0+1 ... [20000]
%     .site        name used in the bank file [lower(C.site.name)]
%
%   1  Bank. Weather and demand do not depend on the system (PV = kWp x output of 1 kW), so
%      the years are generated once and saved, Results/Bank_<site>.mat (P1, L, L_crit per
%      minute, single precision). A later call with the same village, model and settings
%      loads them; everything below then takes minutes.
%   2  Month balance. R0, the array that balances the worst month of the mean year (losses
%      included), sets the scale; R_y per year gives k_month = Q_p(R_y).
%   3  Curve. For each array on the grid, all years run back to back with the battery carried
%      over: deepest discharge E_y (all and critical), largest deficit P_y, longest time
%      below full, spill, energy from the battery, and the day-night cycles. E_p = Q_p(E_y)
%      is the iso-reliability curve (unlimited charging power).
%   4  Design. A day-night cycle runs from sunrise to the next sunrise. It refills one night
%      from empty if the day's net charge (eta_c x surplus - deficit / eta_d) covers the
%      night's draw. The design array is the smallest array (bisection) with at most N of
%      these failing cycles per year. The battery at that array is found by iteration: the
%      99 % deepest discharge sets E, E sets the charging limit c_rate E / DOD, which is
%      applied in the next pass, until E changes by less than 0.1 %.
%
%   Z  .kWp, .factors, .R0, .R_y, .k_month, .R_s, .r (curve)
%      .E_y, .Ec_y, .P_y, .longest_y, .spill_y, .out_y  [years x curve arrays]
%      .bad   failing cycles per year on the curve
%      .Ep, .Ecp, .Pp  [p_list x curve arrays]
%      .sweep  per N: .N, .kWp, .factor, .E (usable), .E_nom, .P, .Pc (charging limit, kW),
%              .E_crit, .days, .r, .spill, .cycles, .longest, .bad, .iter, .E_y
%      .design  the sweep entry for N_design, with .se (standard error of E)
%      .day_demand, .day_crit, .settings, .cfg, .M, .site, .N, .n_years, .time
if nargin < 2, S = struct(); end
d = struct('n_years', 200, 'year_start', [2023 7 1], 'eta_rt', 0.90, 'DOD', 0.90, ...
           'c_rate', 0.5, 'slow_layer', true, 'p_design', 0.99, 'p_list', [0.90 0.95 0.99], ...
           'fit', 'empirical', 'N_design', 5, 'N_list', [1 2 5 10 20], 'factors', 1.0:0.1:4.0, ...
           'n_workers', 0, 'nboot', 500, 'seed0', 20000, 'site', lower(C.site.name));
S = fill_defaults(S, d);
t_all = tic;  h = 1/60;
eta_c = sqrt(S.eta_rt);  eta_d = eta_c;
cfg0 = C.cfg;                          % the village as given, saved for matching
C.cfg.start_date = S.year_start;

% ---------------------------------------------------------------- 1 bank
B = get_bank(C, S, cfg0);
ny = size(B.P1, 2);

% ---------------------------------------------------------------- 2 month balance
fprintf('%s: month balance ...\n', C.site.name);
[E1m, ELm] = deal(zeros(12, ny));
[demand, crit, R_y] = deal(zeros(ny, 1));
for y = 1:ny
    [P1, L, Lc, monm] = year_of(B, y);
    E1m(:, y) = accumarray(monm, P1, [12 1]) * h / 1000;
    ELm(:, y) = accumarray(monm, L,  [12 1]) * h / 1000;
    demand(y) = sum(L) * h / 1000;  crit(y) = sum(Lc) * h / 1000;
    R_y(y) = month_requirement(L, P1, monm, S.eta_rt);
end
R0 = month_requirement_pooled(B, S.eta_rt, E1m, ELm);
m = sum(E1m, 2) ./ max(sum(ELm, 2), eps);
Z.R0 = R0;  Z.R_y = R_y;  Z.k_month = qf(R_y, S.p_design, S.fit);
Z.R_s = max(m) / min(m(m > 0));
Z.day_demand = mean(demand) / 365;  Z.day_crit = mean(crit) / 365;
ratio = sum(E1m(:)) / sum(ELm(:));     % annual output per kWp / annual demand
fprintf('  R0 = %.1f kWp, every month balances in %.0f %% of years from %.1f kWp, R_s = %.2f\n', ...
        R0, 100 * S.p_design, Z.k_month, Z.R_s);

% ---------------------------------------------------------------- 3 curve
kWp = R0 * S.factors(:)';  K = numel(kWp);
fprintf('%s: curve over %d arrays (%.1f-%.1f kWp) ...\n', C.site.name, K, kWp(1), kWp(end));
z = zeros(ny, K);
[Z.E_y, Z.Ec_y, Z.P_y, Z.longest_y, Z.spill_y, Z.out_y] = deal(z);
Z.bad = zeros(1, K);
t0 = tic;
for k = 1:K
    A = chain(B, kWp(k), eta_c, eta_d, Inf);
    Z.E_y(:, k) = A.E;  Z.Ec_y(:, k) = A.Ec;  Z.P_y(:, k) = A.P;
    Z.longest_y(:, k) = A.longest;  Z.spill_y(:, k) = A.spill;  Z.out_y(:, k) = A.out;
    Z.bad(k) = mean(A.bad);
    fprintf('  [%2d/%d] %7.1f kWp  E99 %8.1f kWh  failing cycles %6.1f per year   %s\n', k, K, kWp(k), ...
            qf(A.E, S.p_design, S.fit), Z.bad(k), fmt_duration(toc(t0)));
end
np = numel(S.p_list);
[Z.Ep, Z.Ecp, Z.Pp] = deal(nan(np, K));
for i = 1:np
    for k = 1:K
        Z.Ep(i, k)  = qf(Z.E_y(:, k),  S.p_list(i), S.fit);
        Z.Ecp(i, k) = qf(Z.Ec_y(:, k), S.p_list(i), S.fit);
        Z.Pp(i, k)  = qf(Z.P_y(:, k),  S.p_list(i), S.fit);
    end
end
Z.kWp = kWp;  Z.factors = S.factors(:)';  Z.r = kWp * ratio;

% ---------------------------------------------------------------- 4 design for each N
NL = unique([S.N_list(:)' S.N_design]);
fprintf('%s: design for N = %s failing cycles per year ...\n', C.site.name, mat2str(NL));
for i = 1:numel(NL)
    k = array_for(B, NL(i), kWp, Z.bad, eta_c, eta_d, R0);
    [A, E, Pc, it] = battery(B, k, eta_c, eta_d, S);
    sw = struct('N', NL(i), 'kWp', k, 'factor', k / R0, 'E', E, 'E_nom', E / S.DOD, ...
                'P', qf(A.P, S.p_design, S.fit), 'Pc', Pc / 1000, 'E_crit', qf(A.Ec, S.p_design, S.fit), ...
                'days', E / Z.day_demand, 'r', k * ratio, ...
                'spill', sum(A.spill) / (k * sum(E1m(:))), 'cycles', mean(A.out) / E, ...
                'longest', median(A.longest), 'bad', mean(A.bad), 'iter', it, 'E_y', A.E);
    if i == 1, SW = sw; else, SW(i) = sw; end %#ok<AGROW>
    fprintf('  N = %4g: %7.1f kWp (%.2f x R0)  battery %7.1f kWh usable, charging limit %.0f kW, %d passes\n', ...
            NL(i), k, k / R0, E, Pc / 1000, it);
end
Z.sweep = SW;
D = SW([SW.N] == S.N_design);
st = rng;  rng(12345);  Eb = nan(S.nboot, 1);
for b = 1:S.nboot, Eb(b) = qf(D.E_y(randi(ny, ny, 1)), S.p_design, S.fit); end
rng(st);  D.se = std(Eb(~isnan(Eb)));
Z.design = D;

Z.settings = rmfield(S, {'n_workers', 'nboot'});
Z.cfg = cfg0;  Z.M = C.M;  Z.site = C.site.name;  Z.N = cfg0.N;  Z.n_years = ny;
Z.time = toc(t_all);
end

% ======================================================================== bank
function B = get_bank(C, S, cfg0)
% The simulated years: loaded if saved with the same village, model and settings,
% otherwise generated (in parallel with n_workers) and saved.
f = fullfile(C.root, 'Results', sprintf('Bank_%s.mat', S.site));
want = struct('cfg', cfg0, 'M', C.M, 'year_start', S.year_start, ...
              'slow_layer', S.slow_layer, 'seed0', S.seed0);
if isfile(f)
    I = load(f, 'info');  I = I.info;
    if isequal(I.cfg, want.cfg) && isequal(I.M, want.M) && isequal(I.year_start, want.year_start) ...
            && I.slow_layer == want.slow_layer && I.seed0 == want.seed0 && I.n_years >= S.n_years
        fprintf('%s: loading %d simulated years from %s\n', C.site.name, S.n_years, f);
        B = load(f, 'P1', 'L', 'Lc', 'mon');
        if I.n_years > S.n_years
            B.P1 = B.P1(:, 1:S.n_years);  B.L = B.L(:, 1:S.n_years);
            B.Lc = B.Lc(:, 1:S.n_years);  B.mon = B.mon(:, 1:S.n_years);
        end
        return
    end
    fprintf('%s: saved years do not match the settings: generating them again\n', C.site.name);
end
ny = S.n_years;  nY = 365 * 1440;
fprintf('%s: generating %d years of weather and demand (saved to %s)\n', C.site.name, ny, f);
[P1M, LM, LcM] = deal(zeros(nY, ny, 'single'));
MonM = zeros(365, ny);
progress('init', ny);
if S.n_workers == 0
    for y = 1:ny
        [P1M(:, y), LM(:, y), LcM(:, y), MonM(:, y), tt] = gen_year(C, S, y);
        progress('tick', tt);
    end
else
    q = parallel.pool.DataQueue;
    afterEach(q, @(t) progress('tick', t));
    parfor (y = 1:ny, S.n_workers)
        [a, b, c, dd, tt] = gen_year(C, S, y);
        P1M(:, y) = a;  LM(:, y) = b;  LcM(:, y) = c;  MonM(:, y) = dd;
        send(q, tt);
    end
end
B = struct('P1', P1M, 'L', LM, 'Lc', LcM, 'mon', MonM);
info = want;  info.n_years = ny;  info.site = C.site.name;  info.date = datestr(now);
if ~isfolder(fileparts(f)), mkdir(fileparts(f)); end
save(f, '-struct', 'B', '-v7.3');
save(f, 'info', '-append');
end

function [P1, L, Lc, mon, t] = gen_year(C, S, y)
t0 = tic;
Yr = system_year(C, 365, S.seed0 + y, S.slow_layer);
P1 = single(Yr.P1);  L = single(Yr.Dm.total);  Lc = single(Yr.Dm.critical);  mon = Yr.mon;
t = toc(t0);
end

function [P1, L, Lc, monm] = year_of(B, y)
P1 = double(B.P1(:, y));  L = double(B.L(:, y));  Lc = double(B.Lc(:, y));
monm = repelem(B.mon(:, y), 1440);
end

% ======================================================================== evaluation
function A = chain(B, k, eta_c, eta_d, Pc)
% One array [kWp] over all years back to back, the battery carried from year to year.
% Pc: charging limit [W] (Inf for none). Per year: deepest discharge (all, critical),
% largest deficit, longest time below full, spill, energy taken from the battery, and the
% number of day-night cycles whose net charge does not cover the night.
h = 1/60;  tol = 1e-6;  ny = size(B.P1, 2);  nY = size(B.P1, 1);
z = zeros(ny, 1);
A = struct('E', z, 'Ec', z, 'P', z, 'longest', z, 'spill', z, 'out', z, 'bad', z);
D0 = 0;  Dc0 = 0;  tfull = 0;  lastday = false;  carry = 0;  started = false;
for y = 1:ny
    [P1, L, Lc] = year_of(B, y);
    x  = k * P1 - L;   xc = k * P1 - Lc;
    dS = step(x, eta_c, eta_d, Pc);  dSc = step(xc, eta_c, eta_d, Pc);
    Sx = cumsum(dS);   D  = max(D0 - Sx, cummax(Sx) - Sx);
    Sc = cumsum(dSc);  Dc = max(Dc0 - Sc, cummax(Sc) - Sc);
    A.E(y) = max(D);  A.Ec(y) = max(Dc);  A.P(y) = max(-x) / 1000;
    Dp = [D0; D(1:end-1)];  pos = x > 0;
    A.spill(y) = sum(x(pos)) * h / 1000 - sum(min(dS(pos), Dp(pos))) / eta_c;
    A.out(y) = -sum(dS(~pos));
    b = D > tol;  n = numel(D);  t0 = (y - 1) * nY;
    lz = zeros(n, 1);  lz(~b) = find(~b);  lz = cummax(lz);
    tf = t0 + lz;  tf(lz == 0) = tfull;
    dur = (t0 + (1:n)') - tf;  dur(~b) = 0;
    A.longest(y) = max(dur) / 1440;
    day = P1 > 0;
    [A.bad(y), carry, started] = cycles(day, dS, lastday, carry, started);
    D0 = D(end);  Dc0 = Dc(end);  tfull = tf(end);  lastday = day(end);
end
end

function nb = bad_days(B, k, eta_c, eta_d)
% Day-night cycles per year whose net charge does not cover the night (no charging limit).
ny = size(B.P1, 2);  lastday = false;  carry = 0;  started = false;  total = 0;
for y = 1:ny
    P1 = double(B.P1(:, y));  L = double(B.L(:, y));
    x = k * P1 - L;  dS = x / eta_d;  pos = x > 0;  dS(pos) = eta_c * x(pos);
    day = P1 > 0;
    [c, carry, started] = cycles(day, dS, lastday, carry, started);
    total = total + c;  lastday = day(end);
end
nb = total / ny;
end

function [nbad, carry, started] = cycles(day, dS, lastday, carry, started)
% Net battery energy of each cycle from sunrise to the next sunrise; minutes before the
% first sunrise of the year belong to the cycle carried over from the previous year.
rise = day & ~[lastday; day(1:end-1)];
s = accumarray(cumsum(rise) + 1, dS);
carry = carry + s(1);  nbad = 0;
if numel(s) > 1
    if started, nbad = nbad + (carry < 0); end
    nbad = nbad + sum(s(2:end-1) < 0);
    carry = s(end);  started = true;
end
end

function dS = step(x, eta_c, eta_d, Pc)
% Energy into (+) and out of (-) the battery per minute [kWh].
h = 1/60;  dS = x * h / (1000 * eta_d);  pos = x > 0;
dS(pos) = eta_c * min(x(pos), Pc) * h / 1000;
end

function k = array_for(B, N, kWp, bad, eta_c, eta_d, R0)
% Smallest array with at most N failing cycles per year: bracketed on the curve, then
% bisection to 0.2 %.
j = find(bad <= N, 1);
if isempty(j)
    lo = kWp(end);  hi = 2 * lo;
    while bad_days(B, hi, eta_c, eta_d) > N
        lo = hi;  hi = 2 * hi;
        if hi > 20 * R0, error('size_system: N = %g not reached below 20 x R0', N); end
    end
elseif j == 1
    hi = kWp(1);  lo = hi / 2;
    while bad_days(B, lo, eta_c, eta_d) <= N, hi = lo;  lo = lo / 2; end
else
    lo = kWp(j - 1);  hi = kWp(j);
end
while hi - lo > 2e-3 * hi
    mid = (lo + hi) / 2;
    if bad_days(B, mid, eta_c, eta_d) <= N, hi = mid; else, lo = mid; end
end
k = hi;
end

function [A, E, Pc, it] = battery(B, k, eta_c, eta_d, S)
% Usable capacity covering p_design of years at array k, with the charging limit
% c_rate x nominal capacity, by fixed-point iteration.
Pc = Inf;  E = NaN;
for it = 1:15
    A = chain(B, k, eta_c, eta_d, Pc);
    En = qf(A.E, S.p_design, S.fit);
    done = ~isnan(E) && abs(En - E) <= 1e-3 * En;
    E = En;  Pc = S.c_rate * E / S.DOD * 1000;
    if done, break; end
end
end

% ======================================================================== helpers
function k = month_requirement(L, P1, monm, eta_rt)
% Array [kWp] whose output covers the worst month, f_b share of it via the battery.
EL = accumarray(monm, L, [12 1]);  E1 = accumarray(monm, P1, [12 1]);
ok = E1 > 0 & EL > 0;
k = max(EL(ok) ./ E1(ok));
for it = 1:30
    fb = accumarray(monm, max(L - k * P1, 0), [12 1]) ./ max(EL, eps);
    kn = max(EL(ok) ./ E1(ok) .* (1 + fb(ok) * (1 / eta_rt - 1)));
    done = abs(kn - k) <= 1e-4 * k;  k = kn;
    if done, break; end
end
end

function k = month_requirement_pooled(B, eta_rt, E1m, ELm)
% The same for the mean year: monthly sums and f_b pooled over all years.
h = 1/60;  ny = size(B.P1, 2);
EL = sum(ELm, 2);  E1 = sum(E1m, 2);  ok = E1 > 0 & EL > 0;
k = max(EL(ok) ./ E1(ok));
for it = 1:20
    def = zeros(12, 1);
    for y = 1:ny
        [P1, L, ~, monm] = year_of(B, y);
        def = def + accumarray(monm, max(L - k * P1, 0), [12 1]) * h / 1000;
    end
    fb = def ./ max(EL, eps);
    kn = max(EL(ok) ./ E1(ok) .* (1 + fb(ok) * (1 / eta_rt - 1)));
    done = abs(kn - k) <= 1e-4 * k;  k = kn;
    if done, break; end
end
end

function q = qf(x, p, fit)
% Value x stays below in a share p of years.
x = x(:);  x = x(~isnan(x));  z = -sqrt(2) * erfcinv(2 * p);
switch fit
    case 'empirical'                   % sorted years, (i - 0.5)/n, linear between
        s = sort(x);  n = numel(s);  pos = n * p + 0.5;
        if pos < 1 || pos > n, q = NaN; return; end
        i = floor(pos);  f = pos - i;
        if i >= n, q = s(n); else, q = s(i) + f * (s(i + 1) - s(i)); end
    case 'gumbel'
        b = std(x) * sqrt(6) / pi;  m = mean(x) - 0.5772156649 * b;  q = m - b * log(-log(p));
    case 'lognormal', y = log(max(x, eps));  q = exp(mean(y) + z * std(y));
    case 'normal',    q = mean(x) + z * std(x);
    otherwise, error('size_system: unknown fit %s', fit);
end
end

function progress(cmd, a)
persistent n done t0
if strcmp(cmd, 'init'), n = a;  done = 0;  t0 = tic;  return, end
done = done + 1;  el = toc(t0);  left = el / done * (n - done);
fprintf('  [%*d/%d] year generated in %3.0f s | %s, ~%s left\n', numel(num2str(n)), done, n, a, fmt_duration(el), fmt_duration(left));
end
