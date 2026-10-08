%% VALIDATE_AGGREGATE  Test the two large-village approximations of village_demand
%
%  A. Aggregate path. Behaviour and lighting of a tier with more than n_exact
%     households are drawn as one Gaussian signal. Tested in single-tier villages
%     of 15 and 50 households with only behaviour and lighting left (no fridges,
%     fans, AC, heating or base load; households always home; constant weather):
%     every household exact (n_exact = Inf) against all aggregate (n_exact = 0).
%  B. Mean-only refrigerators. Beyond the first n_exact refrigerators and freezers
%     in the village, each adds only its mean power. Tested in the mixed village of
%     100 at Dodoma. Refrigeration is independent of the other critical loads at
%     constant temperature, so the effect on critical load is isolated by swapping
%     the refrigeration column of an exact run for that of an n_exact = 10 run.
%
%  Spread is measured about the mean daily curve per day type, as a fraction of the
%  mean load, at minute, hour and day resolution; peak is the 99.9th percentile over
%  the mean. Results are averaged over nseed runs of nd days.
%
%  Exact and approximate runs of the same seed use the same random seed. village_demand
%  draws the households (intensity, ownership, occupancy) before anything else, so both
%  runs contain the SAME households, and the comparison measures only the generation
%  method, not a different draw of households.
clear; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
S = load(which('ramp_tiers.mat'));
nd = 70;  nseed = 3;
T = 20 * ones(nd * 1440, 1);                % constant weather: nothing shared
lab = {'minute', 'hour', 'day', 'p99.9'};

%% ---------------------------------------------------------------- A. aggregate path
fprintf('A. Aggregate path: behaviour and lighting only, households always home\n');
fprintf('   %-14s %-8s  %8s %8s %8s %8s\n', 'village', 'path', lab{:});
for k = [3 5]
    for N = [15 50]
        cfg = village_config('dodoma');  cfg.N = N;  cfg.tier_share = double((1:5) == k);
        cfg.own.fridge(:) = 0;  cfg.own.freezer(:) = 0;  cfg.own.fan(:) = 0;
        cfg.own.ac(:) = 0;  cfg.own.heating(:) = 0;  cfg.base_W(:) = 0;
        cfg.p_leave = 0;
        res = zeros(2, 4);
        for path = 1:2
            if path == 1, cfg.n_exact = Inf; else, cfg.n_exact = 0; end
            for sd = 1:nseed
                rng(100 * sd);                   % same households on both paths
                D = village_demand(S, cfg, T);
                res(path, :) = res(path, :) + spread_stats(D.total, D.daytype, nd) / nseed;
            end
        end
        vil = sprintf('tier %d, N=%d', k, N);
        fprintf('   %-14s %-8s  %8.3f %8.3f %8.3f %8.2f\n', vil, 'exact', res(1, :));
        fprintf('   %-14s %-8s  %8.3f %8.3f %8.3f %8.2f\n', '', 'aggr.', res(2, :));
        fprintf('   %-14s %-8s  %+7.1f%% %+7.1f%% %+7.1f%% %+7.1f%%\n', '', 'diff', 100 * (res(2, :) ./ res(1, :) - 1));
    end
end

%% ---------------------------------------------------------------- B. mean-only refrigerators
fprintf('\nB. Mean-only refrigerators: mixed village of 100, Dodoma, fans and AC removed\n');
cfg = village_config('dodoma');  cfg.N = 100;          % default tier shares
cfg.own.fan(:) = 0;  cfg.own.ac(:) = 0;
iR = [];  mrat = zeros(1, nseed);  resR = zeros(2, 4);  resC = zeros(2, 4);  nown = 0;
for sd = 1:nseed
    cfg.n_exact = Inf;  rng(200 + sd);  D1 = village_demand(S, cfg, T);
    cfg.n_exact = 10;   rng(200 + sd);  D2 = village_demand(S, cfg, T);   % same households
    if ~isequal(D1.hh.fridge, D2.hh.fridge) || ~isequal(D1.hh.freezer, D2.hh.freezer)
        error('exact and approximate runs own different appliances');
    end
    if isempty(iR), iR = strcmp(D1.names, 'refrigeration'); end
    R1 = double(D1.comp(:, iR));  R2 = double(D2.comp(:, iR));
    C1 = D1.critical;  C2 = C1 - R1 + R2;             % same village, fridges swapped
    resR = resR + [spread_stats(R1, D1.daytype, nd); spread_stats(R2, D2.daytype, nd)] / nseed;
    resC = resC + [spread_stats(C1, D1.daytype, nd); spread_stats(C2, D1.daytype, nd)] / nseed;
    nown = nown + (sum(D1.hh.fridge) + sum(D1.hh.freezer)) / nseed;
    mrat(sd) = mean(R2) / mean(R1);                        %#ok<SAGROW> should be ~1
end
fprintf('   on average %.0f refrigerators and freezers, of which the first 10 cycle\n', nown);
fprintf('   mean refrigeration load, 10 cycle / all cycle: %s\n', sprintf('%.4f ', mrat));
fprintf('   %-18s %-10s  %8s %8s %8s %8s\n', 'load', 'fridges', lab{:});
fprintf('   %-18s %-10s  %8.3f %8.3f %8.3f %8.2f\n', 'refrigeration', 'all cycle', resR(1, :));
fprintf('   %-18s %-10s  %8.3f %8.3f %8.3f %8.2f\n', '', '10 cycle', resR(2, :));
fprintf('   %-18s %-10s  %8.3f %8.3f %8.3f %8.2f\n', 'critical load', 'all cycle', resC(1, :));
fprintf('   %-18s %-10s  %8.3f %8.3f %8.3f %8.2f\n', '', '10 cycle', resC(2, :));
fprintf('   %-18s %-10s  %+7.1f%% %+7.1f%% %+7.1f%% %+7.1f%%\n', '', 'diff', 100 * (resC(2, :) ./ resC(1, :) - 1));

%% ---------------------------------------------------------------- helper
function r = spread_stats(L, daytype, nd)
% relative spread about the mean daily curve per day type, and 99.9th percentile / mean
X = reshape(double(L), 1440, nd)';  M = X;
for q = 0:1
    s = daytype(:) == q;
    if any(s), M(s, :) = repmat(mean(X(s, :), 1), sum(s), 1); end
end
dev = X - M;  m = mean(X(:));
hr  = mean(reshape(dev', 60, []), 1);                 % hourly block means
srt = sort(X(:));  p = srt(round(0.999 * numel(srt)));
r = [std(dev(:)), std(hr), std(mean(dev, 2)), p] / m;
end