%% VALIDATE_WIND  Check the wind and temperature generators against NASA
%
%  Compares the monthly statistics of the generated series against the
%  NASA POWER climatology they were built from, and plots the diurnal
%  shapes, which the monthly statistics cannot show.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%% ------------------------------------------------------------ inputs
siteNames = {'malmo', 'dodoma'};
nRep      = 20;                   % repetitions of each day
nDiurnal  = 196;                  % day of year for the diurnal figure
months    = 1:12;
names     = month_names();
col       = [0.00 0.45 0.74; 0.85 0.33 0.10];

t_s     = (0 : 1/60 : 24 - 1/60)';
moOfDay = month(datetime(2023,1,1) + days((1:365)' - 1));
%% ------------------------------------------------------------ generate
figAnnual  = figure('Position', [80 80 1000 340]);
figDiurnal = figure('Position', [80 460 1000 300]);

hW = gobjects(1, numel(siteNames));   % handles to the solid lines, for the
hD = gobjects(1, numel(siteNames));   % legends; the dashed ones are unlabelled

for si = 1:numel(siteNames)
    S = config_site(siteNames{si});
    D = fetch_power(S);

    genW = nan(12,1);  refW = nan(12,1);
    genT = nan(12,1);  refT = nan(12,1);
    genR = nan(12,1);  refR = nan(12,1);       % diurnal range

    for mo = months
        dayIdx = find(moOfDay == mo);
        wAll = [];  tAll = [];  rAll = [];
        for rep = 1:nRep
            for n = dayIdx'
                sd = rep*1000 + n + si*100000;    % unique per day, rep, site
                W  = gen_wind_day(D, n, t_s, sd);
                T  = gen_temp_ambient(D, n, t_s, sd);
                wAll(end+1,1) = mean(W);          %#ok<SAGROW>
                tAll(end+1,1) = mean(T);          %#ok<SAGROW>
                rAll(end+1,1) = max(T) - min(T);  %#ok<SAGROW>
            end
        end
        s = month(D.date) == mo;
        genW(mo) = mean(wAll);  refW(mo) = mean(D.WS2M(s), 'omitnan');
        genT(mo) = mean(tAll);  refT(mo) = mean(D.T2M(s),  'omitnan');
        genR(mo) = mean(rAll);
        refR(mo) = mean(D.T2M_MAX(s) - D.T2M_MIN(s), 'omitnan');
    end

    % ---- table --------------------------------------------------------
    fprintf('\n=== %s ===\n', S.name);
    fprintf('%-5s %8s %8s %7s   %8s %8s %7s   %8s %8s\n', 'Month', ...
            'W gen','W NASA','Err %','T gen','T NASA','Err K','dT gen','dT NASA');
    for mo = months
        fprintf('%-5s %8.2f %8.2f %+7.1f   %8.1f %8.1f %+7.1f   %8.1f %8.1f\n', ...
                names{mo}, genW(mo), refW(mo), 100*(genW(mo)-refW(mo))/refW(mo), ...
                genT(mo), refT(mo), genT(mo)-refT(mo), genR(mo), refR(mo));
    end

    % ---- annual cycles -------------------------------------------------
    figure(figAnnual);

    subplot(1,2,1); hold on;
    hW(si) = plot(months, genW, '-o', 'Color', col(si,:), 'LineWidth', 1.4, ...
                  'MarkerFaceColor', col(si,:));
    plot(months, refW, '--', 'Color', col(si,:));
    ylabel('Wind [m/s]'); xlim([1 12]); xticks(1:12); xticklabels(names); grid on;
    title('Monthly mean wind: generated (solid) vs NASA (dashed)');

    subplot(1,2,2); hold on;
    plot(months, genT, '-o', 'Color', col(si,:), 'LineWidth', 1.4, ...
         'MarkerFaceColor', col(si,:));
    plot(months, refT, '--', 'Color', col(si,:));
    ylabel('^\circC'); xlim([1 12]); xticks(1:12); xticklabels(names); grid on;
    title('Monthly mean temperature');

    % ---- diurnal shapes, one realisation each --------------------------
    Wd = gen_wind_day(D,     nDiurnal, t_s, si);   % different seed per site
    Td = gen_temp_ambient(D, nDiurnal, t_s, si);

    figure(figDiurnal);

    subplot(1,2,1); hold on;
    hD(si) = plot(t_s, Wd, 'Color', col(si,:), 'LineWidth', 1.1);
    xlabel('Solar time [h]'); ylabel('Wind [m/s]'); xlim([0 24]); xticks(0:3:24);
    grid on; title(sprintf('Wind, day %d', nDiurnal));

    subplot(1,2,2); hold on;
    plot(t_s, Td, 'Color', col(si,:), 'LineWidth', 1.1);
    xlabel('Solar time [h]'); ylabel('^\circC'); xlim([0 24]); xticks(0:3:24);
    grid on; title(sprintf('Ambient temperature, day %d', nDiurnal));
end
%% ------------------------------------------------------------ finish
labels = cellfun(@(s) config_site(s).name, siteNames, 'UniformOutput', false);

figure(figDiurnal);
subplot(1,2,1); legend(hD, labels, 'Location', 'northwest');
exportgraphics(figDiurnal, fullfile(generator_dir,'figures','diurnal_shapes.pdf'), ...
               'ContentType', 'vector');

figure(figAnnual);
subplot(1,2,1); legend(hW, labels, 'Location', 'best');