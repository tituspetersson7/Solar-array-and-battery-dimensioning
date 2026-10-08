function Wspd = gen_wind_day(D, n, t_s, seed)
%GEN_WIND_DAY  Minute-resolution wind speed for one day [m/s].
%
%   Wspd = gen_wind_day(D, n, t_s, seed)
%
%   D     NASA POWER table from fetch_power
%   n     day of year
%   t_s   solar time [h], one value per minute
%   seed  (optional) random seed
%
%   Built from the climatology for that day of year: a daily mean drawn
%   about the climatological mean with the observed year-to-year spread, a
%   diurnal shape peaking mid-afternoon when surface heating drives the
%   strongest mixing, and correlated minute-scale noise.
%
%   Wind at 2 m (WS2M). Wind at module height is somewhat higher; the
%   difference is absorbed into the cell-temperature correlation.

if nargin >= 4 && ~isempty(seed), rng(seed); end

C = day_climatology(D, n);
N = numel(t_s);

Wday = max(C.Wmean + C.Wsd * randn, 0.3);     % this day's mean, never calm

shape = 1 + 0.30 * cos(2*pi*(t_s - 15)/24);   % averages to 1 over the day
Wspd  = Wday * shape;

sm   = smooth_noise(N, 30);                   % ~30 min correlation
Wspd = max(Wspd + 0.25 * Wday * sm, 0.1);
end
