function [kbar, info] = gen_kbar_series(D, lat, p, n, seed, halfWin)
%GEN_KBAR_SERIES  Daily mean clear-sky index for consecutive days (slow cloud layer).
%
%   [kbar, info] = gen_kbar_series(D, lat, p, n, seed)
%   ...          = gen_kbar_series(D, lat, p, n, seed, halfWin)
%
%   D        NASA POWER table from fetch_power
%   lat, p   latitude and clear-sky parameters, as passed to mean_kc
%   n        [nd x 1] day of year of each simulated day (consecutive days)
%   seed     (optional) random seed
%   halfWin  (optional) half-width of the day-of-year window [days], default 5,
%            as in day_climatology. Wider windows blur the seasonal curve:
%            +/-15 days shifts Malmo's December mean by +3.7 %.
%
%   kbar     [nd x 1] daily clear-sky index, clamped to [0.05, 1]
%   info     .phi      [365 x 1] day-to-day persistence per day of year
%            .phi_all  one value for the whole year, for reporting
%            .halfWin
%
%   The measured daily index is mean_kc's kbar_day. For each day of year its
%   distribution is pooled over all years within +/- halfWin days, so the
%   seasonal curve is smooth instead of stepping at the start of each month.
%
%   Persistence: every measured day is turned into a normal score within its
%   own window (rank -> inverse normal CDF), and phi is the lag-1
%   autocorrelation of those scores, estimated over +/- 30 days (a +/- 5 day
%   window holds only ~200 pairs, too few for a stable estimate). It varies
%   with season at Malmo (about 0.15 in winter to 0.45 in spring).
%   Generation: a latent AR(1) across days,
%       x_d = phi*x_{d-1} + sqrt(1 - phi^2)*e_d,
%   mapped through the window's empirical quantiles: the same Gaussian-copula
%   construction as the rank transform in gen_cloud_day. Runs of dark days
%   therefore occur about as often as in the data.

if nargin < 6 || isempty(halfWin), halfWin = 5; end
phiWin = 30;
if nargin >= 5 && ~isempty(seed), rng(seed); end
n  = double(n(:));  nd = numel(n);

[~, kd] = mean_kc(D, lat, p);
nn   = min(D.n, 365);
ok   = ~isnan(kd);
dist = @(a, b) abs(mod(a - b + 182, 365) - 182);   % days apart, wraps at year end
Phi    = @(x) 0.5 * erfc(-x / sqrt(2));             % no Statistics Toolbox needed
PhiInv = @(u) -sqrt(2) * erfcinv(2 * u);

% --- measured distribution per day of year, and normal scores ------------
S = cell(365, 1);
z = nan(numel(kd), 1);
for d = 1:365
    S{d} = sort(kd(ok & dist(nn, d) <= halfWin));
    i = find(ok & nn == d);
    for j = i'
        u = (sum(S{d} < kd(j)) + 0.5 * sum(S{d} == kd(j))) / numel(S{d});
        z(j) = PhiInv(u);
    end
end

% --- persistence: lag-1 autocorrelation of the scores ---------------------
pair = [days(diff(D.date)) == 1; false] & ~isnan(z) & ~isnan([z(2:end); NaN]);
z0 = z;  z1 = [z(2:end); NaN];
r  = @(s) sum(z0(s) .* z1(s)) / sqrt(sum(z0(s).^2) * sum(z1(s).^2));
phi = zeros(365, 1);
for d = 1:365
    phi(d) = r(pair & dist(nn, d) <= phiWin);
end
phi = min(max(phi, 0), 0.99);
info = struct('phi', phi, 'phi_all', r(pair), 'halfWin', halfWin);

% --- generate --------------------------------------------------------------
x = zeros(nd, 1);  x(1) = randn;
for d = 2:nd
    f = phi(n(d));
    x(d) = f * x(d-1) + sqrt(1 - f^2) * randn;
end
u = Phi(x);

kbar = zeros(nd, 1);
for d = 1:nd
    s  = S{n(d)};  N = numel(s);
    q  = min(max(u(d) * N + 0.5, 1), N);            % position in the sorted sample
    i  = min(floor(q), N - 1);  w = q - i;
    kbar(d) = s(i) * (1 - w) + s(i + 1) * w;
end
kbar = min(max(kbar, 0.05), 1.0);
end
