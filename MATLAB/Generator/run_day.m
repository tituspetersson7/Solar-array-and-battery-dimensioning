%% RUN_DAY  Generate one simulated day: wind, irradiance, temperature
%
%  One wind series drives BOTH the cloud persistence and the cell
%  temperature, so the two are consistent. Everything is written to
%  cache/DaySim.mat; the view_* scripts read that file and generate
%  nothing themselves.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%% ------------------------------------------------------------ inputs
S    = config_site('dodoma');     % 'malmo' | 'dodoma' | 'niamey'
M    = config_model;
n    = 200;                       % day of year
seed = 1;                         % [] for a different day each run
% Each generator calls rng(seed) itself, so each gets its own seed; with a
% shared seed, wind and temperature would draw the same daily anomaly.
sd = @(k) seed * 10 + k;          % k: 1 wind, 2 clouds, 3 temperature ([] stays [])
%% ------------------------------------------------------------ data and calibration
D = fetch_power(S);
p = calibrate_clearsky(D, S.lat, M.f_d);
kbar_month = mean_kc(D, S.lat, p);

kbar = kbar_month(month(datetime(2023,1,1) + days(n-1)));
[W, mu, sigma] = hs_states(kbar);
%% ------------------------------------------------------------ time base and clear sky
t_s = (0 : 1/60 : 24 - 1/60)';
Gc  = clearsky(t_s, n, S.lat, p);
%% ------------------------------------------------------------ wind
% Single source of truth: generated once, used by clouds and temperature.
Wspd = gen_wind_day(D, n, t_s, sd(1));
%% ------------------------------------------------------------ wind-coupled cloud persistence
% A cloud's transit across the sun takes its width divided by the wind
% speed, so persistence scales as 1/W. T_ref is the persistence at the
% reference wind W_ref; the clamps keep it physical at the extremes.
T_smooth = M.T_ref * M.W_ref ./ Wspd;
T_smooth = min(max(T_smooth, M.T_smooth_min), M.T_smooth_max);
%% ------------------------------------------------------------ irradiance
[G, kc, state] = gen_cloud_day(Gc, W, mu, sigma, T_smooth, sd(2));
%% ------------------------------------------------------------ temperature
T_amb  = gen_temp_ambient(D, n, t_s, sd(3));
T_cell = cell_temperature(T_amb, G, Wspd, M.NOCT);
%% ------------------------------------------------------------ save
save(fullfile(generator_dir, 'cache', 'DaySim.mat'), ...
     't_s','Gc','G','kc','state','Wspd','T_smooth','T_amb','T_cell', ...
     'S','M','n','kbar','W','p');
%% ------------------------------------------------------------ summary
dl = Gc > 0;
fprintf('\n%s, day %d\n', S.name, n);
fprintf('  kbar target %.3f, generated %.3f\n', kbar, sum(G)/sum(Gc));
fprintf('  state fractions  target %.3f %.3f %.3f\n', W);
fprintf('                 realised %.3f %.3f %.3f\n', ...
        mean(state(dl)==1), mean(state(dl)==2), mean(state(dl)==3));
fprintf('  wind      %.1f m/s  (%.1f to %.1f)\n', mean(Wspd), min(Wspd), max(Wspd));
fprintf('  T_smooth  %.0f min   (%.0f to %.0f)\n', ...
        mean(T_smooth), min(T_smooth), max(T_smooth));
fprintf('  ambient   %.1f C     (%.1f to %.1f)\n', mean(T_amb), min(T_amb), max(T_amb));
fprintf('  cell peak %.1f C, max rise %.1f K\n', max(T_cell), max(T_cell - T_amb));
fprintf('\nSaved cache/DaySim.mat\n');
