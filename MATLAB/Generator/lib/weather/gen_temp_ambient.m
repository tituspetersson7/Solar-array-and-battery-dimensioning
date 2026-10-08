function T_amb = gen_temp_ambient(D, n, t_s, seed)
%GEN_TEMP_AMBIENT  Minute-resolution ambient temperature for one day [C].
%
%   T_amb = gen_temp_ambient(D, n, t_s, seed)
%
%   D     NASA POWER table from fetch_power
%   n     day of year
%   t_s   solar time [h], one value per minute
%   seed  (optional) random seed
%
%   The daily mean and range come from the climatology for that day of
%   year. The diurnal curve peaks at 15:00 rather than at solar noon,
%   reflecting the thermal lag of the ground and air column, and its mean
%   over the day equals the daily mean by construction.

if nargin >= 4 && ~isempty(seed), rng(seed); end

C = day_climatology(D, n);
N = numel(t_s);

Tday = C.Tmean + C.Tsd * randn;               % this day's mean
A    = max(C.Tmax - C.Tmin, 1);               % diurnal range [K]

t_peak = 15;
T_amb  = Tday + 0.5*A * cos(2*pi*(t_s - t_peak)/24);

T_amb = T_amb + 0.5 * smooth_noise(N, 120);   % ~2 h correlation
end
