%% VALIDATE_CLOUDS  Statistical check of the cloud layer at both sites
%
%  Each selected month is generated nRep times, using the SAME wind-coupled
%  smoothing window as run_day, so this validates the pipeline as it is
%  actually run. Two properties are checked against their targets: the mean
%  clear-sky index, which should reproduce the NASA POWER value used to
%  parameterise it, and the distribution of the instantaneous index, which
%  should follow the three-state density.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%% ------------------------------------------------------------ inputs
siteNames = {'malmo', 'dodoma'};
months    = [1 4 7 10];
nRep      = 100;                  % repetitions of each month
M         = config_model;

edges = 0:0.02:1.4;
ctr   = edges(1:end-1) + diff(edges)/2;
names = month_names();
col   = [0.00 0.45 0.74; 0.85 0.33 0.10];
%% ------------------------------------------------------------ generate
res = struct();
for si = 1:numel(siteNames)
    S = config_site(siteNames{si});
    D = fetch_power(S);
    p = calibrate_clearsky(D, S.lat, M.f_d);
    kbar_month = mean_kc(D, S.lat, p);

    t_s     = (0 : 1/60 : 24 - 1/60)';
    moOfDay = month(datetime(2023,1,1) + days((1:365)' - 1));

    for mi = 1:numel(months)
        mo = months(mi);
        kb = kbar_month(mo);
        [W, mu, sigma] = hs_states(kb);
        dayIdx = find(moOfDay == mo);

        counts = zeros(1, numel(edges)-1);
        dailyK = [];  windAll = [];  tsAll = [];

        for rep = 1:nRep
            for n = dayIdx'
                Gc = clearsky(t_s, n, S.lat, p);
                if sum(Gc) == 0, continue; end
                sd = rep*1000 + n + si*100000;

                % wind-coupled persistence, exactly as in run_day
                Wspd = gen_wind_day(D, n, t_s, sd);
                Ts   = min(max(M.T_ref * M.W_ref ./ Wspd, ...
                               M.T_smooth_min), M.T_smooth_max);

                [G, kc] = gen_cloud_day(Gc, W, mu, sigma, Ts, sd);

                counts = counts + histcounts(kc(Gc>0), edges);
                dailyK(end+1,1)  = sum(G)/sum(Gc);   %#ok<SAGROW>
                windAll(end+1,1) = mean(Wspd);       %#ok<SAGROW>
                tsAll(end+1,1)   = mean(Ts);         %#ok<SAGROW>
            end
        end

        res(si,mi).name   = S.name;
        res(si,mi).month  = mo;
        res(si,mi).kbNASA = kb;
        res(si,mi).kbGen  = mean(dailyK);
        res(si,mi).kbStd  = std(dailyK);
        res(si,mi).wind   = mean(windAll);
        res(si,mi).Tsm    = mean(tsAll);
        res(si,mi).nDays  = numel(dailyK);
        res(si,mi).pdfGen = counts / sum(counts) / (edges(2)-edges(1));
        res(si,mi).W      = W;
        res(si,mi).mu     = mu;
        res(si,mi).sigma  = sigma;
    end
end
%% ------------------------------------------------------------ plot
figure('Position', [80 80 1200 320]);
for mi = 1:numel(months)
    subplot(1, numel(months), mi); hold on;
    h = gobjects(1, 2*numel(siteNames));
    for si = 1:numel(siteNames)
        r = res(si,mi);
        h(2*si-1) = bar(ctr, r.pdfGen, 1, 'FaceColor', col(si,:), ...
                        'FaceAlpha', 0.35, 'EdgeColor', 'none');
        h(2*si)   = plot(ctr, hs_pdf(ctr, r.W, r.mu, r.sigma), ...
                         'Color', col(si,:), 'LineWidth', 1.6);
    end
    xlim([0 1.4]); ylim([0 9]); grid on; xlabel('k_c');
    if mi == 1
        ylabel('Probability density');
        legend(h, {[res(1,mi).name ' generated'], [res(1,mi).name ' model'], ...
                   [res(2,mi).name ' generated'], [res(2,mi).name ' model']}, ...
               'Location', 'north');
    else
        yticklabels([]);
    end
    title(sprintf('%s   $\\bar{k}_c$ = %.2f / %.2f', names{months(mi)}, ...
                  res(1,mi).kbNASA, res(2,mi).kbNASA), 'Interpreter', 'latex');
end
exportgraphics(gcf, fullfile(generator_dir,'figures','kc_histograms.pdf'), ...
               'ContentType','vector');
%% ------------------------------------------------------------ table
fprintf('\nWind-coupled smoothing window, T_ref %g min at W_ref %g m/s\n', ...
        M.T_ref, M.W_ref);
fprintf('\n%-8s %-5s %8s %10s %9s %8s %8s %9s %7s\n', ...
        'Site','Mon','NASA','Generated','Err [%]','Std','Wind','T_smooth','Days');
for si = 1:numel(siteNames)
    for mi = 1:numel(months)
        r = res(si,mi);
        fprintf('%-8s %-5s %8.3f %10.3f %+9.1f %8.3f %8.1f %9.0f %7d\n', ...
                r.name, names{r.month}, r.kbNASA, r.kbGen, ...
                100*(r.kbGen - r.kbNASA)/r.kbNASA, r.kbStd, ...
                r.wind, r.Tsm, r.nDays);
    end
end
