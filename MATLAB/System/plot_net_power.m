%% PLOT_NET_POWER  Daily and seasonal phase of PV and demand, from the saved runs
%
%  Reads Results/Bank_<site>.mat (the simulated years) and Results/SystemSizing_<site>.mat
%  (the design) written by validate_system; generates nothing. For each site:
%    - mean daily course of PV at the design array, demand and critical load, in the worst
%      and the best month (by demand over production per kW), averaged over all years;
%      shaded where demand exceeds PV, i.e. what the battery must supply
%    - a monthly table: demand, PV at the design array, their ratio, and f_b
%    - f_b over the year at the design array, and the seasonal numbers for Sec. res-net
%  Saves Results/NetPower_sites.pdf.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  root = setup_project;
sites = {'dodoma', 'malmo'};
resDir = fullfile(root, 'Results');
mname = month_names();
h = 1/60;  t = (0.5:1440) / 60;        % hour of the day, clock time

figure('Name', 'Net power', 'Position', [80 80 1300 750]);
for s = 1:numel(sites)
    site = sites{s};
    Zs = load(fullfile(resDir, sprintf('SystemSizing_%s.mat', site)), 'Z');  Z = Zs.Z;
    kWp = Z.design.kWp;
    fprintf('\n%s: loading the simulated years ...\n', Z.site);
    B = load(fullfile(resDir, sprintf('Bank_%s.mat', site)), 'P1', 'L', 'Lc', 'mon');
    ny = size(B.P1, 2);

    % ---------------------------------------------------------- sums per month and minute of day
    [SP, SL, SC] = deal(zeros(1440, 12));  nd = zeros(1, 12);
    [EPV, EL, DEF] = deal(zeros(12, 1));
    for y = 1:ny
        P = kWp * reshape(double(B.P1(:, y)), 1440, 365);      % W
        L = reshape(double(B.L(:, y)), 1440, 365);
        C = reshape(double(B.Lc(:, y)), 1440, 365);
        mon = B.mon(:, y)';
        for m = 1:12
            d = mon == m;
            SP(:, m) = SP(:, m) + sum(P(:, d), 2);
            SL(:, m) = SL(:, m) + sum(L(:, d), 2);
            SC(:, m) = SC(:, m) + sum(C(:, d), 2);
            nd(m) = nd(m) + sum(d);
            EPV(m) = EPV(m) + sum(P(:, d), 'all') * h / 1000;
            EL(m)  = EL(m)  + sum(L(:, d), 'all') * h / 1000;
            DEF(m) = DEF(m) + sum(max(L(:, d) - P(:, d), 0), 'all') * h / 1000;
        end
    end
    clear B
    mP = SP ./ nd / 1000;  mL = SL ./ nd / 1000;  mC = SC ./ nd / 1000;    % kW, mean day
    dPV = EPV ./ nd';  dL = EL ./ nd';                                      % kWh/day
    fb_m = DEF ./ EL;  fb = sum(DEF) / sum(EL);
    [~, mw] = max(dL ./ dPV);  [~, mb] = min(dL ./ dPV);

    % ---------------------------------------------------------- numbers
    fprintf('%s at the design array, %.1f kWp, %d years\n', Z.site, kWp, ny);
    fprintf('  f_b over the year %.2f\n', fb);
    fprintf('  month   demand   PV       PV/demand  f_b    [kWh/day]\n');
    for m = 1:12
        fprintf('  %-5s %7.1f %8.1f %8.2f %7.2f\n', mname{m}, dL(m), dPV(m), dPV(m) / dL(m), fb_m(m));
    end
    yrL = sum(EL) / sum(nd);  yrP = sum(EPV) / sum(nd);
    fprintf('  worst month %s: demand %+.0f %% of the annual mean, production %+.0f %% of the annual mean\n', ...
            mname{mw}, 100 * (dL(mw) / yrL - 1), 100 * (dPV(mw) / yrP - 1));
    fprintf('  best month  %s: demand %+.0f %%, production %+.0f %%\n', ...
            mname{mb}, 100 * (dL(mb) / yrL - 1), 100 * (dPV(mb) / yrP - 1));
    fprintf('  production per kW: Dec %.2f, Jan %.2f of June\n', dPV(12) / dPV(6), dPV(1) / dPV(6));
    [pk, ipk] = max(mL(:, mw));
    fprintf('  worst month: demand peaks at %.1f kW around %02d:%02d\n', pk, floor(t(ipk)), round(60 * mod(t(ipk), 1)));

    % ---------------------------------------------------------- plot
    for j = 1:2
        m = [mw mb];  m = m(j);
        subplot(2, 2, 2 * (s - 1) + j);  hold on;
        lo = min(mP(:, m), mL(:, m));
        fill([t fliplr(t)], [lo' fliplr(mL(:, m)')], [0.85 0.85 0.85], 'EdgeColor', 'none');
        plot(t, mP(:, m), 'LineWidth', 1.3);
        plot(t, mL(:, m), 'LineWidth', 1.3);
        plot(t, mC(:, m), '--', 'LineWidth', 1);
        xlim([0 24]);  xticks(0:3:24);  grid on;
        xlabel('clock time [h]');  ylabel('kW');
        if j == 1, w = 'worst'; else, w = 'best'; end
        title(sprintf('%s, %s (%s month), %.0f kWp', Z.site, mname{m}, w, kWp));
        if s == 1 && j == 1
            legend('battery supplies', 'PV', 'demand', 'critical', 'Location', 'northwest');
        end
    end
end
exportgraphics(gcf, fullfile(resDir, 'NetPower_sites.pdf'), 'ContentType', 'vector');
fprintf('\nSaved Results/NetPower_sites.pdf\n');
