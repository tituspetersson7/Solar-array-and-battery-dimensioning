function T_cell = cell_temperature(T_amb, G, Wspd, NOCT)
%CELL_TEMPERATURE  PV cell temperature with wind correction [C].
%
%   T_cell = cell_temperature(T_amb, G, Wspd, NOCT)
%
%   Skoplaki & Palyvos (2009), Table 3, Nusselt-Jurgess form:
%
%     T_cell = T_amb + 9.5/(5.7 + 3.8*Wspd) * (NOCT-20)/800 * G
%
%   Wind scales the temperature RISE rather than subtracting from ambient,
%   so the cell never falls below air temperature. At Wspd = 1 m/s the
%   factor is unity and the expression reduces to the standard NOCT
%   correlation, 1 m/s being the NOCT reference wind speed.

fw     = 9.5 ./ (5.7 + 3.8 * Wspd);
T_cell = T_amb + fw .* (NOCT - 20)/800 .* G;
end
