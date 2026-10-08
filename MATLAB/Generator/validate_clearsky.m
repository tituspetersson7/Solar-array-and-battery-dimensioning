%% VALIDATE_CLEARSKY  Clear-sky layer alone, with no cloud model
%
%  Use this when something looks wrong: it isolates the deterministic
%  envelope from the stochastic layer on top of it.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%% ------------------------------------------------------------ inputs
S = config_site('malmo');
M = config_model;
n = 196;                          % day of year to plot
%% ------------------------------------------------------------ calibrate
D = fetch_power(S);
p = calibrate_clearsky(D, S.lat, M.f_d, true);   % prints the month table
%% ------------------------------------------------------------ one day
t_s = (0 : 1/60 : 24 - 1/60)';
[G_c, G_b, G_d, sunUp] = clearsky(t_s, n, S.lat, p);

fprintf('\n%s, day %d\n', S.name, n);
fprintf('  day length  %.2f h\n',        sum(sunUp)/60);
fprintf('  peak        %.0f W/m^2\n',    max(G_c));
fprintf('  daily total %.2f kWh/m^2\n',  sum(G_c)/60/1000);

figure;
plot(t_s, G_c, 'LineWidth', 1.5); hold on;
plot(t_s, G_b, '--');  plot(t_s, G_d, ':');
xlabel('Solar time [h]'); ylabel('Irradiance [W/m^2]');
title(sprintf('Clear-sky GHI, %s, day %d', S.name, n));
legend('Global','Beam','Diffuse','Location','north');
xlim([0 24]); xticks(0:3:24); grid on;
