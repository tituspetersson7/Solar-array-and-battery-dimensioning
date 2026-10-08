function [mask, offset_min] = dark_awake_mask(lat, lon, utc, dst, doy, wake_min, bed_min, elev_on)
%DARK_AWAKE_MASK Minutes (local clock time) that are dark and within waking hours.
%   [mask, offset_min] = dark_awake_mask(lat, lon, utc, dst, doy, wake_min, bed_min)
%   [mask, offset_min] = dark_awake_mask(..., elev_on)
%
%   lat, lon   site coordinates [deg]
%   utc        standard-time offset from UTC [h] (Malmo 1, Dodoma 3)
%   dst        true if the site uses summer time (EU rule, approx. day 88-301)
%   doy        [nd x 1] day of year of each simulated day
%   wake_min, bed_min   waking hours in clock minutes (S.wake_min, S.bed_min)
%   elev_on    sun elevation [deg] below which lights are needed (default 3)
%
%   mask        [nd*1440 x 1] logical, local clock time
%   offset_min  [nd*1440 x 1] clock minus solar time [min]; to align demand with a
%               solar-time PV series, demand at clock minute t belongs to solar
%               minute t - offset_min (equation of time ignored, as in the PV model).
if nargin < 8, elev_on = 3; end
doy = double(doy(:)); nd = numel(doy);
t_clock = repmat((0:1439)', 1, nd);
off = (utc * 15 - lon) * 4 * ones(1, nd);                % minutes
if dst, off = off + 60 * (doy' >= 88 & doy' <= 301); end
t_solar = (t_clock - off) / 60;                           % hours
dec = 23.45 * sind(360 * (284 + doy') / 365);
w = 15 * (t_solar - 12);
sin_el = sind(dec) .* sind(lat) + cosd(dec) .* cosd(lat) .* cosd(w);
awake = t_clock >= wake_min & t_clock < bed_min;
mask = (sin_el < sind(elev_on)) & awake;
mask = mask(:);
offset_min = repmat(off, 1440, 1);  offset_min = offset_min(:);
end
