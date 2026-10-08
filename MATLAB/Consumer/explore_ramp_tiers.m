%% EXPLORE_RAMP_TIERS  Look inside ramp_tiers.mat: tables and three figures.
%   Finds ramp_tiers.mat in Consumer/data, wherever it is run from.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
S = load('ramp_tiers.mat');                      % load into a struct, not the workspace
ch = {'phone', 'cooking', 'other'};  nq = size(S.Q, 5);
t  = (0:1439)' / 60;                             % clock hours

% ---------------------------------------------------------------- 1. daily energy table
fprintf('\nAverage behavioural energy per household [kWh/day] (weekday, weekend averaged 5:2)\n');
fprintf('%6s %9s %9s %9s %9s   %s\n', 'tier', 'phone', 'cooking', 'other', 'total', 'lighting installed');
for k = 1:5
    E = (5 * squeeze(S.Emean(k, 1, :)) + 2 * squeeze(S.Emean(k, 2, :))) / 7;
    fprintf('%6d %9.3f %9.3f %9.3f %9.3f   %3d W, %.0f %% on while dark and awake\n', ...
            k, E, sum(E), double(S.light_P(k)), 100 * S.light_mean(k));
end
fprintf('\nCorrelation time tau [min] (how long a deviation from the average day persists)\n');
fprintf('%6s %9s %9s %9s %9s\n', 'tier', 'phone', 'cooking', 'other', 'lighting');
for k = 1:5
    fprintf('%6d %9.0f %9.0f %9.0f %9.0f\n', k, S.tau(k, :), S.light_tau(k));
end
fprintf('(tau = 1 with zero energy means the tier has no appliance in that channel)\n');

% ---------------------------------------------------------------- 2. average day per tier
figure('Name', 'Average weekday per tier');
for k = 1:5
    subplot(5, 1, k);
    M = squeeze(S.mu(k, 1, :, :))';              % [1440 x 3] W
    area(t, M);  xlim([0 24]);  ylabel('W');
    title(sprintf('Tier %d: average weekday (lighting not included, it depends on the site)', k));
    if k == 1, legend(ch, 'Location', 'northwest'); end
end
xlabel('local clock time [h]');

% ---------------------------------------------------------------- 3. what the quantile table Q means
k = 5;  c = 2;                                   % tier 5, cooking
Qk = reshape(double(S.Q(k, 1, c, :, :)), 96, nq);    % [96 bins x 101 percentiles]
tb = ((0:95)' + 0.5) * 0.25;                     % bin centres [h]
figure('Name', 'Quantile table, tier 5 cooking');
plot(tb, Qk(:, [51 76 91 96 100]), 'LineWidth', 1.2);  hold on;
plot(t, squeeze(S.mu(k, 1, c, :)), 'k', 'LineWidth', 2);
legend('median', '75th pct', '90th pct', '95th pct', '99th pct', 'mean', 'Location', 'northwest');
xlim([0 24]);  xlabel('local clock time [h]');  ylabel('W');
title('Tier 5 cooking, weekday: distribution of one household''s load in each 15-min slot');

% ---------------------------------------------------------------- 4. lighting on-fraction
figure('Name', 'Lighting on-fraction');
plot(linspace(0, 100, size(S.light_Q, 2)), S.light_Q', 'LineWidth', 1.2);
xlabel('percentile');  ylabel('share of installed lighting on');
legend(arrayfun(@(k) sprintf('tier %d', k), 1:5, 'UniformOutput', false), 'Location', 'northwest');
title('How much of the installed lighting is on, while dark and awake');
