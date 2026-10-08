function L = household_surrogate(S, tier, daytype, darkawake, stream)
%HOUSEHOLD_SURROGATE Behavioural load of ONE household, from universal RAMP tier statistics.
%   L = household_surrogate(S, tier, daytype, darkawake)
%   L = household_surrogate(S, tier, daytype, darkawake, stream)
%
%   S          struct from load('ramp_tiers.mat')
%   tier       MTF tier 1..5
%   daytype    [nd x 1] 0 = weekday, 1 = weekend, one entry per simulated day
%   darkawake  [nd*1440 x 1] logical: minutes that are dark AND the household is awake
%              (from dark_awake_mask.m). Lighting is drawn only in these minutes.
%   stream     RandStream (optional). If omitted, the global generator is used:
%              call rng(k) before the call for reproducible realisation k.
%
%   L          [nd*1440 x 4] load in W at 1-min steps, LOCAL CLOCK TIME, columns
%              1 lighting, 2 phone, 3 cooking, 4 other.
%              Which columns are CRITICAL is decided in the dispatch, not here.
%
%   Not included (added in the MATLAB layer): base/standby load, refrigeration,
%   fans, air conditioning, space heating, household intensity factor, occupancy.
%
%   Method (Gaussian copula, validated against held-out RAMP output):
%   per channel, a latent AR(1) signal with correlation time tau is mapped through
%   RAMP's empirical quantile table of each 15-min bin; each day's latent is then
%   shifted (bisection) so that the day's energy equals a draw from RAMP's
%   daily-energy distribution. Lighting uses the same scheme on the on-fraction of
%   installed lighting, restricted to dark-and-awake minutes. Base MATLAB only.

if nargin < 5, stream = []; end
daytype = double(daytype(:)); nd = numel(daytype); nT = nd * 1440;
darkawake = logical(darkawake(:));
assert(numel(darkawake) == nT, 'darkawake must have nd*1440 elements');
it = find(double(S.tiers(:)) == tier, 1);
assert(~isempty(it), 'tier must be one of S.tiers');
nq = size(S.Q, 5);  nIter = 14;
bin = repmat(repelem((1:96)', 15), 1, nd);          % [1440 x nd]
we = daytype' == 1;
L = zeros(nT, 4);

% ---------------------------------------------------------------- phone, cooking, other
for c = 1:3
    Em = double(reshape(S.Emean(it, :, c), 1, 2));   % kWh/day [weekday weekend]
    if all(Em == 0), continue; end
    Es  = double(S.Esd(it, c));
    tau = double(S.tau(it, c));
    T0 = reshape(double(S.Q(it, 1, c, :, :)), 96, nq);
    T1 = reshape(double(S.Q(it, 2, c, :, :)), 96, nq);
    Z  = reshape(ar1(nT, tau, stream), 1440, nd);
    target = max(Em(daytype' + 1) + Es * rn(stream, 1, nd), 0);
    lo = -4 * ones(1, nd);  hi = 4 * ones(1, nd);
    for k = 1:nIter
        mid = (lo + hi) / 2;
        E = sum(qmap(Z + mid, T0, T1, we, bin, nq), 1) / 60e3;
        up = E < target;
        lo(up) = mid(up);  hi(~up) = mid(~up);
    end
    X = qmap(Z + (lo + hi) / 2, T0, T1, we, bin, nq);
    L(:, c + 1) = X(:);
end

% ---------------------------------------------------------------- lighting
Qf = double(S.light_Q(it, :));  grid = linspace(0, 1, numel(Qf));
M  = reshape(darkawake, 1440, nd);
Z  = reshape(ar1(nT, double(S.light_tau(it)), stream), 1440, nd);
target = min(max(double(S.light_mean(it)) + double(S.light_sd(it)) * rn(stream, 1, nd), 0), 1);
nM = sum(M, 1);  has = nM > 0;
lo = -4 * ones(1, nd);  hi = 4 * ones(1, nd);
for k = 1:nIter
    mid = (lo + hi) / 2;
    F = interp1(grid, Qf, 0.5 * erfc(-(Z + mid) / sqrt(2)));
    m = sum(F .* M, 1) ./ max(nM, 1);
    up = m < target;
    lo(up) = mid(up);  hi(~up) = mid(~up);
end
F = interp1(grid, Qf, 0.5 * erfc(-(Z + (lo + hi) / 2) / sqrt(2))) .* M;
F(:, ~has) = 0;
L(:, 1) = double(S.light_P(it)) * F(:);
end

% ------------------------------------------------------------------------------------
function x = ar1(n, tau, stream)
% Unit-variance AR(1) with correlation time tau [min], 1-min steps, stationary start.
phi = exp(-1 / max(tau, 1e-6));
e = rn(stream, n, 1);
x = filter(sqrt(1 - phi^2), 1, e);
x = filter(1, [1 -phi], x, phi * rn(stream, 1, 1));      % stationary initial state
end

function X = qmap(Z, T0, T1, we, bin, nq)
% Inverse empirical CDF per 15-min bin; weekday table T0, weekend table T1.
u = 0.5 * erfc(-Z / sqrt(2));
q = u * (nq - 1) + 1;  i = min(floor(q), nq - 1);  w = q - i;
lin = @(T) T(sub2ind([96 nq], bin, i)) .* (1 - w) + T(sub2ind([96 nq], bin, i + 1)) .* w;
X = lin(T0);
if any(we)
    X1 = lin(T1);  X(:, we) = X1(:, we);
end
end

function x = rn(stream, varargin)
% randn from a given RandStream, or from the global generator if stream is empty.
if isempty(stream), x = randn(varargin{:}); else, x = randn(stream, varargin{:}); end
end
