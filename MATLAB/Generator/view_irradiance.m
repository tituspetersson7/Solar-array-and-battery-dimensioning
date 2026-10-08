%% VIEW_IRRADIANCE  Plot the irradiance side of the last run_day
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;

f = fullfile(generator_dir, 'cache', 'DaySim.mat');
if ~isfile(f), error('No simulation found. Run run_day first.'); end
load(f);

figure('Position', [80 80 900 700]);

subplot(4,1,1);
plot(t_s, Gc, 'k--'); hold on; plot(t_s, G, 'LineWidth', 1.1);
ylabel('W/m^2'); legend('Clear sky','Generated'); grid on;
title(sprintf('%s, day %d, $\\bar{k}_c$ = %.2f', S.name, n, kbar), ...
      'Interpreter', 'latex');

subplot(4,1,2);
plot(t_s, kc, 'LineWidth', 1.1);
ylabel('k_c'); ylim([0 1.4]); grid on;

subplot(4,1,3);
plot(t_s, state, 'LineWidth', 1.1);
ylabel('Sky state'); ylim([0 3.5]); yticks(0:3); grid on;

subplot(4,1,4);
plot(t_s, T_smooth, 'LineWidth', 1.1);
ylabel('T_{smooth} [min]'); xlabel('Solar time [h]'); grid on;

set(findobj(gcf, 'Type', 'axes'), 'XLim', [0 24], 'XTick', 0:3:24);   % one day, all panels

exportgraphics(gcf, fullfile(generator_dir,'figures','res_day_irradiance.pdf'), ...
               'ContentType', 'vector');