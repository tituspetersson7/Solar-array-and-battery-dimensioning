%% VIEW_TEMPERATURE  Plot the temperature side of the last run_day
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;

f = fullfile(generator_dir, 'cache', 'DaySim.mat');
if ~isfile(f), error('No simulation found. Run run_day first.'); end
load(f);

figure('Position', [80 80 900 620]);

subplot(3,1,1);
plot(t_s, Wspd, 'LineWidth', 1.1);
ylabel('Wind [m/s]'); grid on;
title(sprintf('%s, day %d', S.name, n));

subplot(3,1,2);
plot(t_s, T_amb, 'LineWidth', 1.1); hold on;
plot(t_s, T_cell, 'LineWidth', 1.1);
ylabel('^\circC'); legend('Ambient','Cell','Location','northwest'); grid on;

subplot(3,1,3);
plot(t_s, T_cell - T_amb, 'LineWidth', 1.1);
ylabel('Cell rise [K]'); xlabel('Solar time [h]'); grid on;

set(findobj(gcf, 'Type', 'axes'), 'XLim', [0 24], 'XTick', 0:3:24);   % one day, all panels

exportgraphics(gcf, fullfile(generator_dir,'figures','res_day_temperature.pdf'), ...
               'ContentType', 'vector');