%% VIEW_SLOW_LAYER  Plot the results of the last validate_slow_layer
%
%  Reads cache/slow_layer_results.mat; generates nothing. Same style as
%  validate_clouds: colour = site (Malmo blue, Dodoma orange), generated =
%  shaded, reference = solid line of the same colour.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;

f = fullfile(generator_dir, 'cache', 'slow_layer_results.mat');
if ~isfile(f), error('No results found. Run validate_slow_layer first.'); end
load(f, 'res', 'ny', 'mo', 'edges', 'ctr', 'dx', 'names');

col  = [0.00 0.45 0.74; 0.85 0.33 0.10];
site = arrayfun(@(r) r.S.name, res, 'UniformOutput', false);

%% ------------------------------------------------------------ 1. kc histograms (twin of kc_histograms.pdf)
months = [1 4 7 10];
figure('Position', [80 80 1200 320]);
for mi = 1:numel(months)
    m = months(mi);
    subplot(1, numel(months), mi);  hold on;
    h = gobjects(1, 2*numel(res));
    for si = 1:numel(res)
        r = res(si);
        [W, mu, sg] = hs_states(r.km(m));
        h(2*si-1) = bar(ctr, r.H(m, :) / sum(r.H(m, :)) / dx, 1, 'FaceColor', col(si,:), ...
                        'FaceAlpha', 0.35, 'EdgeColor', 'none');
        h(2*si)   = plot(ctr, hs_pdf(ctr, W, mu, sg), 'Color', col(si,:), 'LineWidth', 1.6);
    end
    xlim([0 1.4]); ylim([0 9]); grid on; xlabel('k_c');
    if mi == 1
        ylabel('Probability density');
        legend(h, {[site{1} ' slow layer'], [site{1} ' model'], ...
                   [site{2} ' slow layer'], [site{2} ' model']}, 'Location', 'north');
    else
        yticklabels([]);
    end
    title(sprintf('%s   $\\bar{k}_c$ = %.2f / %.2f', names{m}, res(1).km(m), res(2).km(m)), ...
          'Interpreter', 'latex');
end
exportgraphics(gcf, fullfile(generator_dir, 'figures', 'slow_layer_kc_histograms.pdf'), ...
               'ContentType', 'vector');

%% ------------------------------------------------------------ 2. daily clear-sky index, quantiles per month
% slow layer = shaded bands (10-90 %, 25-75 %); NASA = lines (median solid,
% quartiles dashed, 10/90 % dotted); monthly kbar = grey band (10-90 %)
figure('Position', [80 80 1100 330]);
p = [10 25 50 75 90];  x = 1:12;
for si = 1:numel(res)
    r = res(si);
    QN = mquant(r.kN, r.moN, p);  QG = mquant(r.kr, mo, p);  QO = mquant(r.ko, mo, p);
    subplot(1, 2, si);  hold on;
    band = @(lo, hi, c, a) fill([x fliplr(x)], [lo' fliplr(hi')], c, 'FaceAlpha', a, 'EdgeColor', 'none');
    h1 = band(QG(:,1), QG(:,5), col(si,:), 0.20);
    h2 = band(QG(:,2), QG(:,4), col(si,:), 0.35);
    h3 = band(QO(:,1), QO(:,5), [0.3 0.3 0.3], 0.45);
    h4 = plot(x, QN(:,3), '-', 'Color', col(si,:), 'LineWidth', 1.6);
    plot(x, QN(:,[2 4]), '--', 'Color', col(si,:), 'LineWidth', 1.0);
    h5 = plot(x, QN(:,1), ':', 'Color', col(si,:), 'LineWidth', 1.4);
    plot(x, QN(:,5), ':', 'Color', col(si,:), 'LineWidth', 1.4);
    xlim([1 12]);  ylim([0 1.1]);  grid on;  box on;
    xticks(x);  xticklabels(cellfun(@(s) s(1), names, 'UniformOutput', false));
    xlabel('Month');  title(sprintf('%s: daily clear-sky index', site{si}));
    if si == 1
        ylabel('$\bar{k}_{c,d}$', 'Interpreter', 'latex');
    else
        yticklabels([]);
        legend([h2 h1 h3 h4 h5], {'slow layer 25-75 %', 'slow layer 10-90 %', 'monthly layer 10-90 %', ...
                'NASA median (quartiles dashed)', 'NASA 10 / 90 %'}, 'Location', 'south', 'FontSize', 8);
    end
end
exportgraphics(gcf, fullfile(generator_dir, 'figures', 'slow_layer_daily_quantiles.pdf'), ...
               'ContentType', 'vector');

%% ------------------------------------------------------------ 3. runs of dark days
figure('Position', [80 80 1100 330]);
for si = 1:numel(res)
    r = res(si);  yrs = [r.nyN ny];  cnt = zeros(2, 6);
    for j = 1:2
        L = r.L{j};  cnt(j, :) = [arrayfun(@(k) sum(L == k), 1:5), sum(L >= 6)] / yrs(j);
    end
    subplot(1, 2, si);  hold on;
    bar(1:6, cnt(2, :), 0.7, 'FaceColor', col(si,:), 'FaceAlpha', 0.35, 'EdgeColor', 'none', ...
        'DisplayName', [site{si} ' slow layer']);
    plot(1:6, cnt(1, :), '-o', 'Color', col(si,:), 'LineWidth', 1.4, 'MarkerFaceColor', col(si,:), ...
         'DisplayName', [site{si} ' NASA']);
    xlim([0.4 6.6]);  ylim([0 40]);  grid on;
    xticks(1:6);  xticklabels({'1', '2', '3', '4', '5', '6+'});
    xlabel('Run length [days]');  title(sprintf('%s: runs of dark days', site{si}));
    legend('Location', 'northeast');
    if si == 1, ylabel('Runs per year'); else, yticklabels([]); end
end
exportgraphics(gcf, fullfile(generator_dir, 'figures', 'slow_layer_dark_runs.pdf'), ...
               'ContentType', 'vector');

%% ------------------------------------------------------------ helpers
function Q = mquant(k, m, p)
% per-month percentiles p of k, linear interpolation (no Statistics Toolbox)
Q = zeros(12, numel(p));
for j = 1:12
    v = sort(k(m == j & ~isnan(k)));  n = numel(v);
    Q(j, :) = interp1(((1:n) - 0.5) / n * 100, v, p, 'linear', 'extrap');
end
end
