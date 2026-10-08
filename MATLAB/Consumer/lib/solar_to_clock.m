function y = solar_to_clock(x, offset_min)
%SOLAR_TO_CLOCK Move a continuous minute series from solar time to local clock time.
%   y = solar_to_clock(x, offset_min)
%
%   x           [n x k] series on a solar-time grid, 1-min steps, continuous across
%               days (e.g. PV power, irradiance, wind, ambient temperature)
%   offset_min  [n x 1] clock minus solar time [min] for each minute of the CLOCK
%               grid, as returned by dark_awake_mask (includes summer time)
%   y           [n x k] the same series on the clock grid:
%               y(t) = x(t - offset_min(t)), linear interpolation between minutes
%
%   The first offset_min minutes need solar data from before the start of x; they
%   take the first value of x (night for PV, so exact there). At the spring change
%   to summer time one clock hour is skipped, and in autumn one is repeated, as on
%   a real clock. Equation of time is ignored, consistently with dark_awake_mask.
n = size(x, 1);
t = (0:n-1)';
ts = t - offset_min(:);
ts = min(max(ts, 0), n - 1);                 % hold the end values outside the record
y = interp1(t, x, ts, 'linear');
if isvector(x) && size(y, 2) ~= size(x, 2), y = y(:); end
end
