function [G, kc, state] = gen_cloud_day(Gc, W, mu, sigma, smoothMin, seed)
%GEN_CLOUD_DAY  Minute-resolution irradiance for one day.
%
%   [G, kc, state] = gen_cloud_day(Gc, W, mu, sigma, smoothMin, seed)
%
%   Gc         clear-sky irradiance, one value per minute [W/m^2]
%   W          [W1 W2 W3] state weights, from hs_states
%   mu, sigma  [1x3] truncated-normal parameters, from hs_states
%   smoothMin  smoothing window [min]. Scalar, or a vector the same length
%              as Gc for a wind-coupled window that varies minute by minute.
%   seed       (optional) random seed
%
%   G      generated irradiance [W/m^2]
%   kc     clear-sky index, NaN at night
%   state  1, 2 or 3 during daylight, 0 at night
%
%   The smoothing window is CENTRED on each sample. A trailing window
%   would delay every cloud edge by half the window length and would give
%   the first samples of the day an artificially short window.

if nargin >= 6 && ~isempty(seed), rng(seed); end

N     = numel(Gc);
day   = Gc > 0;                               % daylight minutes only
Nd    = sum(day);

kc    = nan(N,1);
state = zeros(N,1);

if Nd == 0, G = zeros(N,1); return; end

% --- 1. smooth noise, with a window that may vary along the day ---------
r = randn(Nd,1);

if isscalar(smoothMin)
    win = max(1, round(smoothMin)) * ones(Nd,1);
else
    if numel(smoothMin) ~= N
        error('smoothMin must be scalar or the same length as Gc.');
    end
    win = max(1, round(smoothMin(day)));
end

x = movmean_var(r, win);

% --- 2. flatten to a uniform distribution, keeping the ordering ---------
[~, idx] = sort(x);
flat      = zeros(Nd,1);
flat(idx) = ((1:Nd)' - 0.5) / Nd;

% --- 3. thresholds: state 3 lowest, state 1 highest ---------------------
t3 = W(3);
t2 = W(3) + W(2);

s            = ones(Nd,1);
s(flat < t2) = 2;
s(flat < t3) = 3;

% --- 4. position inside the state's own band ----------------------------
lo = zeros(Nd,1);  hi = zeros(Nd,1);
lo(s==3) = 0;   hi(s==3) = t3;
lo(s==2) = t3;  hi(s==2) = t2;
lo(s==1) = t2;  hi(s==1) = 1;

u = (flat - lo) ./ max(hi - lo, eps);
u = min(max(u, 1e-6), 1 - 1e-6);

% --- 5. inverse truncated-normal CDF (no toolbox needed) ----------------
m  = mu(s)';  sg = sigma(s)';
pmin = 0.5 * (1 + erf((0 - m) ./ (sg*sqrt(2))));
pp   = pmin + u .* (1 - pmin);
kcd  = max(m + sg .* sqrt(2) .* erfinv(2*pp - 1), 0);

kc(day)    = kcd;
state(day) = s;

% --- 6. irradiance ------------------------------------------------------
G      = zeros(N,1);
G(day) = kcd .* Gc(day);
end

%% ----------------------------------------------------------------------
function y = movmean_var(x, win)
%MOVMEAN_VAR  Centred moving average with a per-sample window length.
%   Uses a cumulative sum, so cost is linear in the number of samples
%   regardless of window size.
n  = numel(x);
c  = [0; cumsum(x(:))];
h  = max(0, round((win(:) - 1)/2));           % half-width per sample
i  = (1:n)';
lo = max(1, i - h);
hi = min(n, i + h);
y  = (c(hi+1) - c(lo)) ./ (hi - lo + 1);
end