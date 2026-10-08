function M = config_model()
%CONFIG_MODEL  Model parameters shared by every script.
%
%   Keeping these in one place means a parameter is never set to one value
%   in the simulation and a different value in a validation script.

% --- clear sky ----------------------------------------------------------
M.f_d          = 0.589;   % diffuse fraction, from the Malmo PVGIS fit

% --- cloud layer --------------------------------------------------------
M.T_ref        = 12;      % cloud persistence at the reference wind [min]
M.W_ref        = 3;       % reference wind speed [m/s]
M.T_smooth_min = 1;       % clamps on the persistence [min]
M.T_smooth_max = 120;

% --- PV module ----------------------------------------------------------
M.NOCT         = 45;      % nominal operating cell temperature [C]
M.gamma        = -0.0035; % power temperature coefficient [1/K]
M.eta_sys      = 0.85;    % assumed system efficiency [-]
end
