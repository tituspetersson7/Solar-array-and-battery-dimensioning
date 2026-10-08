function T = gen_temp_series(D, n, phi, seed)
%GEN_TEMP_SERIES  Continuous multi-day ambient temperature [C], 1-min steps, SOLAR time.
%
%   T = gen_temp_series(D, n, phi, seed)
%
%   D     NASA POWER table from fetch_power
%   n     [nd x 1] day of year of each simulated day
%   phi   day-to-day persistence of the daily-mean anomaly (lag-1 autocorrelation,
%         0 = independent days as in gen_temp_ambient; measure it from the NASA
%         daily T2M anomalies)
%   seed  (optional) random seed
%
%   Same model as gen_temp_ambient, extended over many days:
%     - the daily-mean anomaly is AR(1) across days, so warm and cold spells persist,
%       while its spread stays C.Tsd;
%     - daily mean and diurnal range change smoothly around midnight (3-h blend)
%       instead of stepping, which leaves each day's mean essentially unchanged;
%     - the minute-scale noise runs continuously through midnight.

if nargin >= 4 && ~isempty(seed), rng(seed); end
n = n(:);  nd = numel(n);  nT = nd * 1440;

Tm = zeros(nd, 1);  Tsd = zeros(nd, 1);  A = zeros(nd, 1);
for d = 1:nd
    C = day_climatology(D, n(d));
    Tm(d) = C.Tmean;  Tsd(d) = C.Tsd;  A(d) = max(C.Tmax - C.Tmin, 1);
end

xi = zeros(nd, 1);  xi(1) = randn;
for d = 2:nd
    xi(d) = phi * xi(d-1) + sqrt(1 - phi^2) * randn;   % unit variance, persistent
end
Tday = Tm + Tsd .* xi;

blend = 180;                                           % minutes
Tbar = mavg(repelem(Tday, 1440), blend);
Arng = mavg(repelem(A,    1440), blend);

t_s = mod((0:nT-1)', 1440) / 60;                       % solar hours
t_peak = 15;
T = Tbar + 0.5 * Arng .* cos(2*pi*(t_s - t_peak)/24) + 0.5 * smooth_noise(nT, 120);
end

function y = mavg(x, w)
% Centred moving average over w samples, window shrinking at the ends
% (cumulative-sum form: exact, O(n) memory).
n = numel(x);  h = floor(w / 2);  c = [0; cumsum(x(:))];
lo = max((1:n)' - h, 1);  hi = min((1:n)' + h, n);
y = (c(hi + 1) - c(lo)) ./ (hi - lo + 1);
end
