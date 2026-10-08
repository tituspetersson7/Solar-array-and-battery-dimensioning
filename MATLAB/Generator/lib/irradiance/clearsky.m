function [G_c, G_b, G_d, sunUp] = clearsky(t_s, n, lat, p)
%CLEARSKY  Clear-sky global horizontal irradiance [W/m^2].
%
%   [G_c, G_b, G_d, sunUp] = clearsky(t_s, n, lat, p)
%
%   t_s  solar time [h], column vector over one day
%   n    day of year
%   lat  latitude [deg], negative = southern hemisphere
%   p    struct with tau_bar, dtau, n_0, f_d, from calibrate_clearsky

G_sc = 1367;                                % solar constant [W/m^2]

% ---- geometry ----------------------------------------------------------
dec   = 23.45 * sind(360*(284 + n)/365);    % declination [deg]
omega = 15 * (t_s - 12);                    % hour angle [deg]
cosz  = sind(dec)*sind(lat) + cosd(dec)*cosd(lat)*cosd(omega);
sunUp = cosz > 0;
cosz  = max(cosz, 0);

m        = zeros(size(cosz));               % air mass, capped at the horizon
m(sunUp) = min(1 ./ cosz(sunUp), 38);

% ---- irradiance --------------------------------------------------------
tau = p.tau_bar - p.dtau * cosd(360*(n - p.n_0)/365);
transmitted = tau.^m;

G_b = G_sc * cosz .* transmitted;                   % direct beam
G_d = p.f_d * G_sc * cosz .* (1 - transmitted);     % diffuse
G_c = G_b + G_d;                                    % global horizontal

G_c(~sunUp) = 0;  G_b(~sunUp) = 0;  G_d(~sunUp) = 0;
end
