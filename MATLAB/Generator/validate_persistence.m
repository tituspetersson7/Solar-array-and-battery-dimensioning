%% VALIDATE_PERSISTENCE  Sensitivity of the generated series to T_ref
%
%  T_ref is the only parameter in the irradiance chain not fixed by
%  reference data. By construction it should change the TIMING of cloud
%  spells without disturbing the distribution of the clear-sky index.
%  This script sweeps it at both sites in a cloudy and a clear month, and
%  reports both: the invariants, which should stay flat, and the
%  run-length statistics, which should not.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%% ------------------------------------------------------------ inputs
siteNames = {'malmo', 'dodoma'};
months    = [1 7];                % one cloudy, one clear at each site
TrefVec   = [3 6 12 25 50];       % cloud persistence sweep [min]
nRep      = 20;                   % repetitions of each day
longRun   = 15;                   % "long" outage threshold [min]
M         = config_model;

names = month_names();
col   = [0.00 0.45 0.74; 0.85 0.33 0.10];
mrk   = {'-o', '-s'};             % one marker per month
t_s   = (0 : 1/60 : 24 - 1/60)';
moOfDay = month(datetime(2023,1,1) + days((1:365)' - 1));
%% ------------------------------------------------------------ sweep
nC  = numel(siteNames) * numel(months);
res = struct('label', cell(nC,1), 'kb', [], 'si', [], 'mi', [], 'data', []);
c   = 0;

for si = 1:numel(siteNames)
    S = config_site(siteNames{si});
    D = fetch_power(S);
    p = calibrate_clearsky(D, S.lat, M.f_d);
    kbar_month = mean_kc(D, S.lat, p);

    for mi = 1:numel(months)
        mo = months(mi);
        kb = kbar_month(mo);
        [W, mu, sigma] = hs_states(kb);
        dayIdx = find(moOfDay == mo);

        out = nan(numel(TrefVec), 5);
        for k = 1:numel(TrefVec)
            kbs = [];  sds = [];  runs = [];  frac = [];
            for rep = 1:nRep
                for n = dayIdx'
                    Gc = clearsky(t_s, n, S.lat, p);
                    if sum(Gc) == 0, continue; end
                    sd = rep*1000 + n + si*100000;

                    Wspd = gen_wind_day(D, n, t_s, sd);
                    Ts   = min(max(TrefVec(k) * M.W_ref ./ Wspd, ...
                                   M.T_smooth_min), M.T_smooth_max);
                    [G, kc, state] = gen_cloud_day(Gc, W, mu, sigma, Ts, sd);

                    kbs(end+1,1) = sum(G)/sum(Gc);        %#ok<SAGROW>
                    sds(end+1,1) = std(kc, 'omitnan');    %#ok<SAGROW>

                    obs = state == 3;                     % sun obstructed
                    d   = diff([0; obs; 0]);
                    i0  = find(d ==  1);
                    i1  = find(d == -1) - 1;
                    L   = i1 - i0 + 1;
                    runs = [runs; L];                     %#ok<SAGROW>

                    lost = Gc .* (1 - kc);
                    lost(isnan(lost)) = 0;
                    longLost = 0;
                    for r = find(L > longRun)'
                        longLost = longLost + sum(lost(i0(r):i1(r)));
                    end
                    frac(end+1,1) = longLost / max(sum(lost), eps);  %#ok<SAGROW>
                end
            end
            out(k,:) = [mean(kbs), mean(sds), mean(runs), ...
                        prctile(runs,95), 100*mean(frac)];
        end

        c = c + 1;
        res(c).label = sprintf('%s %s', S.name, names{mo});
        res(c).kb = kb;  res(c).si = si;  res(c).mi = mi;  res(c).data = out;
    end
end
%% ------------------------------------------------------------ table
fprintf('\nSweep of T_ref, %d repetitions of each day\n', nRep);
fprintf('\n%-14s %8s | %8s %8s | %9s %9s %10s\n', ...
        'Case', 'T_ref', 'kbar', 'sd k_c', 'run mean', 'run p95', ...
        sprintf('E >%dmin', longRun));
for c = 1:nC
    for k = 1:numel(TrefVec)
        if k == 1, lbl = res(c).label; else, lbl = ''; end
        fprintf('%-14s %8g | %8.3f %8.3f | %9.1f %9.0f %9.0f%%\n', ...
                lbl, TrefVec(k), res(c).data(k,:));
    end
    fprintf('\n');
end
fprintf(['The kbar and sd columns should be flat: the rank transform fixes\n' ...
         'the distribution regardless of the window. The right three should\n' ...
         'not: they describe the timing, which is what T_ref controls.\n']);
%% ------------------------------------------------------------ plot
figure('Position', [80 80 1100 330]);
ttl = {'Invariant: mean clear-sky index', ...
       'Mean obstructed-sun run length', ...
       sprintf('Lost energy in runs > %d min', longRun)};
colIdx = [1 1 3 3 5];   % which column of data each panel uses (3rd panel: 5)

for c = 1:nC
    r = res(c);
    subplot(1,3,1); hold on;
    plot(TrefVec, r.data(:,1), mrk{r.mi}, 'Color', col(r.si,:), ...
         'LineWidth', 1.4, 'MarkerFaceColor', col(r.si,:), 'DisplayName', r.label);

    subplot(1,3,2); hold on;
    plot(TrefVec, r.data(:,3), mrk{r.mi}, 'Color', col(r.si,:), ...
         'LineWidth', 1.4, 'MarkerFaceColor', col(r.si,:), 'DisplayName', r.label);

    subplot(1,3,3); hold on;
    plot(TrefVec, r.data(:,5), mrk{r.mi}, 'Color', col(r.si,:), ...
         'LineWidth', 1.4, 'MarkerFaceColor', col(r.si,:), 'DisplayName', r.label);
end

for k = 1:3
    subplot(1,3,k); grid on; xlabel('T_{ref} [min]'); title(ttl{k});
end
subplot(1,3,1); ylabel('$\bar{k}_c$', 'Interpreter','latex'); ylim([0 1]);
legend('Location','southwest','FontSize',7);
subplot(1,3,2); ylabel('Run length [min]');
subplot(1,3,3); ylabel('[%]'); ylim([0 100]);

exportgraphics(gcf, fullfile(generator_dir,'figures','persistence_sweep.pdf'), ...
               'ContentType', 'vector');