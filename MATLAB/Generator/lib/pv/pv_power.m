function P = pv_power(G, T_cell, P_stc, M)
%PV_POWER  DC output of a PV array [kW].
%
%   P = pv_power(G, T_cell, P_stc, M)
%
%   G       global horizontal irradiance [W/m^2]
%   T_cell  cell temperature [C]
%   P_stc   array rating at standard test conditions [kW]
%   M       model parameters from config_model (uses gamma, eta_sys)
%
%   Skoplaki & Palyvos (2009), the standard linear temperature correlation.

P = P_stc * (G/1000) .* (1 + M.gamma*(T_cell - 25)) * M.eta_sys;
P = max(P, 0);
end
