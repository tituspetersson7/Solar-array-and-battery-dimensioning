%% VALIDATE_SYSTEM  Array and battery sized together for both sites, with checks and plots
%
%  For every site in `sites`: size_system generates the simulated years once (saved as
%  Results/Bank_<site>.mat and reused while village and model are unchanged), computes the
%  iso-reliability curves, and dimensions the system by the rule: the array refills one
%  night from an empty battery on all but N days a year, and the battery, with its
%  charging limit, covers p of years. The design is then run with the dispatch model on
%  new years (run_lifetime): the share of those years with nothing unserved should be p.
%
%  Each site is saved to Results/SystemSizing_<site>.mat (run_lifetime reuses it) and
%  Results/SystemSizing_<site>.pdf as soon as it is done; a site that fails is reported and
%  skipped. Everything printed is also written to Results/validate_system_log.txt.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  root = setup_project;

%% ------------------------------------------------------------ inputs
sites      = {'dodoma'};
start_date = [2023 1 1];
N          = 100;
tier_share = [0.40 0.40 0.20 0.00 0.00];
hh_seed    = 1;

Sz = struct();                         % size_system settings (see there for all)
Sz.n_years    = 200;
Sz.N_design   = 5;                     % days a year the array may fail to refill a night
Sz.N_list     = [1 2 5 10 20];
Sz.factors    = 1.0:0.1:4.0;           % curve, multiples of R0
Sz.p_design   = 0.99;
Sz.p_list     = [0.90 0.95 0.99];
Sz.fit        = 'empirical';
Sz.eta_rt     = 0.90;
Sz.DOD        = 0.90;
Sz.c_rate     = 0.5;                   % charging limit, kW per kWh nominal
Sz.slow_layer = true;
Sz.n_workers  = 10;
n_test     = 50;                       % new years for the test of the design

resDir = fullfile(root, 'Results');  if ~isfolder(resDir), mkdir(resDir); end
diary(fullfile(resDir, 'validate_system_log.txt'));
fprintf('validate_system started %s\n', datestr(now));
done = {};  failed = {};  All = {};  T_all = tic;
ip = find(abs(Sz.p_list - Sz.p_design) < 1e-9, 1);  if isempty(ip), ip = numel(Sz.p_list); end

for s = 1:numel(sites)
    siteName = sites{s};
    try
        fprintf('\n================================================================ %s\n', upper(siteName));
        t_site = tic;
        C = system_setup(siteName, N, tier_share, start_date);
        C.cfg.hh_seed = hh_seed;
        Ss = Sz;  Ss.site = siteName;

        % -------------------------------------------------------- sizing
        Z = size_system(C, Ss);
        save(fullfile(resDir, sprintf('SystemSizing_%s.mat', siteName)), 'Z', '-v7.3');
        Dz = Z.design;  SW = Z.sweep;  K = numel(Z.kWp);
        pv_year = Z.r * Z.day_demand * 365;            % kWh per year per curve array

        % -------------------------------------------------------- tables
        fprintf('\n%s, %d households, demand %.1f kWh/day (critical %.1f), %d years, R_s = %.2f\n', ...
                Z.site, N, Z.day_demand, Z.day_crit, Z.n_years, Z.R_s);
        fprintf('  R0 = %.1f kWp (worst month of the mean year); every month balances in %.0f %% of years from %.1f kWp\n', ...
                Z.R0, 100 * Sz.p_design, Z.k_month);
        fprintf('\n  curve: battery covering a share of years (usable kWh), unlimited charging power\n');
        hdr = sprintf('  %5s %7s %6s %5s %7s %7s', 'xR0', 'kWp', '/hh', 'r', 'months', 'fail/yr');
        for i = 1:numel(Sz.p_list), hdr = [hdr sprintf(' %8s', sprintf('E%.0f%%', 100 * Sz.p_list(i)))]; end %#ok<AGROW>
        fprintf('%s %6s %7s %6s %6s %8s\n', hdr, 'days', 'E_crit', 'P kW', 'spill', 'longest');
        for k = 1:K
            fprintf('  %5.2f %7.1f %6.2f %5.2f %6.0f%% %7.1f%s %6.2f %7.1f %6.1f %5.0f%% %7.1fd\n', ...
                    Z.factors(k), Z.kWp(k), Z.kWp(k) / N, Z.r(k), 100 * mean(Z.R_y <= Z.kWp(k)), Z.bad(k), ...
                    sprintf(' %8.1f', Z.Ep(:, k)), Z.Ep(ip, k) / Z.day_demand, Z.Ecp(ip, k), Z.Pp(ip, k), ...
                    100 * mean(Z.spill_y(:, k)) / pv_year(k), median(Z.longest_y(:, k)));
        end
        fprintf('\n  designs: array refills one night from empty on all but N days a year; battery covers %.0f %% of years\n', ...
                100 * Sz.p_design);
        fprintf('  %5s %7s %5s %6s %5s %8s %8s %6s %6s %7s %7s %7s %6s %8s %7s\n', 'N', 'kWp', 'xR0', '/hh', 'r', ...
                'E usable', 'E nom.', 'days', 'P kW', 'P_ch kW', 'E_crit', 'cycles', 'spill', 'longest', 'fail/yr');
        for i = 1:numel(SW)
            w = SW(i);
            row = sprintf('  %5g %7.1f %5.2f %6.2f %5.2f %8.1f %8.1f %6.2f %6.1f %7.0f %7.1f %7.0f %5.0f%% %7.1fd %7.1f', ...
                          w.N, w.kWp, w.factor, w.kWp / N, w.r, w.E, w.E_nom, w.days, w.P, w.Pc, w.E_crit, ...
                          w.cycles, 100 * w.spill, w.longest, w.bad);
            if w.N == Sz.N_design, row = [row '  <- design']; end %#ok<AGROW>
            fprintf('%s\n', row);
        end
        fprintf('\n  design (N = %g):\n', Dz.N);
        fprintf('    array    %.1f kWp (%.2f per household, %.2f x R0), annual output / demand r = %.2f\n', ...
                Dz.kWp, Dz.kWp / N, Dz.factor, Dz.r);
        fprintf('    battery  %.1f kWh usable +/- %.1f (s.e.), %.1f kWh nominal, %.2f days of demand\n', ...
                Dz.E, Dz.se, Dz.E_nom, Dz.days);
        fprintf('             discharging %.1f kW, charging %.0f kW (%.1f C)\n', Dz.P, Dz.Pc, Sz.c_rate);
        fprintf('    critical load only would need %.1f kWh usable; %.0f cycles per year, spilled %.0f %% of PV\n', ...
                Dz.E_crit, Dz.cycles, 100 * Dz.spill);

        % -------------------------------------------------------- test on new years
        St = struct('kWp', Dz.kWp, 'E_bess', Dz.E_nom * (1 + 1e-9), 'P_bess', Dz.P, 'c_rate', Sz.c_rate, ...
                    'eta_rt', Sz.eta_rt, 'DOD', Sz.DOD, 'slow_layer', Sz.slow_layer, ...
                    'n_years', 10, 'site', siteName);
        Ct = C;  Ct.cfg.start_date = [2023 7 1];
        fprintf('\n%s: testing the design on %d new years\n', Z.site, 10 * ceil(n_test / 10));
        Rt = run_lifetimes(Ct, 100 + (1:ceil(n_test / 10)), St, Sz.n_workers, sprintf('  %s test ', Z.site));
        Uy = vertcat(Rt.E_unserved_year);
        T.ok = Uy(:, 1) <= 1e-6;  T.pass = mean(T.ok);
        T.sd = sqrt(Sz.p_design * (1 - Sz.p_design) / numel(T.ok));
        T.unserved = Uy;  T.served_deferrable = [Rt.served_deferrable]';
        fprintf('  %.1f %% of %d new years with nothing unserved (expect %.1f +/- %.1f %%), deferrable served %.1f %%\n', ...
                100 * T.pass, numel(T.ok), 100 * Sz.p_design, 100 * T.sd, 100 * mean(T.served_deferrable));
        save(fullfile(resDir, sprintf('SystemSizing_%s.mat', siteName)), 'Z', 'T', '-v7.3');
        All{end+1} = Z; %#ok<SAGROW>
        fprintf('Saved Results/SystemSizing_%s.mat (%.0f min)\n', siteName, toc(t_site) / 60);
        done{end+1} = sprintf('%-8s N = %g: %7.1f kWp (%.2f x R0, %.2f/hh)  %7.1f kWh usable (%.2f days)  %5.1f kW  critical %5.1f kWh  test %5.1f %%', ...
                              Z.site, Dz.N, Dz.kWp, Dz.factor, Dz.kWp / N, Dz.E, Dz.days, Dz.P, Dz.E_crit, 100 * T.pass); %#ok<SAGROW>
    catch err
        fprintf('\n%s FAILED: %s\n', upper(siteName), err.message);
        for q = 1:numel(err.stack), fprintf('    in %s (line %d)\n', err.stack(q).name, err.stack(q).line); end
        failed{end+1} = siteName; %#ok<SAGROW>
        continue
    end

    % ------------------------------------------------------------ plots (a failure here keeps the result)
    try
        figure('Name', sprintf('System sizing, %s', Z.site), 'Position', [80 80 1400 800]);
        subplot(2, 2, 1);
        semilogy(Z.kWp, Z.Ep', '-', 'LineWidth', 1);  hold on;
        set(gca, 'ColorOrderIndex', 1);  semilogy(Z.kWp, Z.Ecp', '--');
        xline(Z.k_month, ':', 'every month balances');
        plot([SW.kWp], [SW.E], 'ko', 'MarkerFaceColor', 'w');
        text([SW.kWp], [SW.E], arrayfun(@(v) sprintf('  N=%g', v), [SW.N], 'UniformOutput', false), 'FontSize', 8);
        plot(Dz.kWp, Dz.E, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'k');
        xlabel('array [kWp]');  ylabel('battery, usable [kWh]');  grid on;
        legend([arrayfun(@(p) sprintf('%.0f %% of years', 100 * p), Sz.p_list, 'UniformOutput', false), ...
                arrayfun(@(p) sprintf('critical, %.0f %%', 100 * p), Sz.p_list, 'UniformOutput', false)], ...
               'Location', 'northeast');
        title(sprintf('%s: battery against array (equal reliability along each line)', Z.site));

        subplot(2, 2, 2);
        semilogy(Z.kWp, max(Z.bad, 0.01), '-');  hold on;
        plot([SW.kWp], [SW.N], 'ko', 'MarkerFaceColor', 'w');
        plot(Dz.kWp, Dz.N, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'k');
        xlabel('array [kWp]');  ylabel('days per year');  grid on;
        title('Days on which the array does not refill one night from empty');

        subplot(2, 2, 3);
        yyaxis left;   plot(Z.kWp, Z.Ep(ip, :) / Z.day_demand, '-');  ylabel('battery [days of demand]');
        yyaxis right;  plot(Z.kWp, median(Z.longest_y, 1), '-');      ylabel('median longest time below full [days]');
        xlabel('array [kWp]');  grid on;  title('Autonomy and how long the battery stays below full');

        subplot(2, 2, 4);
        plot(Z.kWp, Z.r, '-', Z.kWp, mean(Z.spill_y, 1) ./ pv_year, '-');
        xlabel('array [kWp]');  grid on;
        legend('r = annual output / demand', 'share of PV spilled', 'Location', 'best');
        title('Ratios');
        exportgraphics(gcf, fullfile(resDir, sprintf('SystemSizing_%s.pdf', siteName)), 'ContentType', 'vector');

        figure('Name', sprintf('Design years, %s', Z.site), 'Position', [80 80 1400 380]);
        plot_dist(subplot(1, 3, 1), subplot(1, 3, 2), subplot(1, 3, 3), Dz.E_y, Dz.E, ...
                  'E_y, usable [kWh]', sprintf('%s at %.1f kWp: deepest discharge per year', Z.site, Dz.kWp));
        exportgraphics(gcf, fullfile(resDir, sprintf('SystemSizing_%s_years.pdf', siteName)), 'ContentType', 'vector');
    catch perr
        fprintf('  plot failed (%s); the result is saved\n', perr.message);
    end
end

%% ------------------------------------------------------------ sites together
if numel(All) > 1
    try
        figure('Name', 'Sites', 'Position', [80 80 900 450]);
        for s = 1:numel(All)
            Z = All{s};  SW = Z.sweep;
            semilogy(Z.factors, Z.Ep(ip, :) / Z.day_demand, '-', 'DisplayName', Z.site);  hold on;
            plot([SW.factor], [SW.days], 'ko', 'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
        end
        xlabel('array / R0 (worst month of the mean year)');  ylabel('battery [days of demand]');
        grid on;  legend('Location', 'northeast');
        title(sprintf('Battery covering %.0f %% of years against relative array size; circles: N = %s', ...
                      100 * Sz.p_design, mat2str(Sz.N_list)));
        exportgraphics(gcf, fullfile(resDir, 'SystemSizing_sites.pdf'), 'ContentType', 'vector');
    catch perr
        fprintf('  site plot failed (%s)\n', perr.message);
    end
end

fprintf('\n================================================================ SUMMARY\n');
fprintf('array refills a night on all but N days a year, battery covers %.0f %% of years (%s), %d households\n', ...
        100 * Sz.p_design, Sz.fit, N);
fprintf('finished %s after %.1f h\n', datestr(now), toc(T_all) / 3600);
fprintf('  %s\n', done{:});
if ~isempty(failed), fprintf('  failed: %s\n', strjoin(failed, ', ')); end
diary off;

%% ======================================================================== local functions
function plot_dist(a1, a2, a3, x, rating, lab, ttl)
% Histogram with normal, lognormal and Gumbel fits, the rating, and Q-Q plots.
x = x(:);  n = numel(x);  mu = mean(x);  sd = std(x);
y = log(max(x, eps));  ml = mean(y);  sl = std(y);
b = sd * sqrt(6) / pi;  m = mu - 0.5772156649 * b;
axes(a1);  hold on;
histogram(x, max(5, round(sqrt(n))), 'Normalization', 'pdf', 'FaceColor', [0.8 0.8 0.8]);
g = linspace(0.8 * min(x), 1.2 * max(x), 300);
plot(g, exp(-(g - mu).^2 / (2 * sd^2)) / (sd * sqrt(2 * pi)), 'LineWidth', 1.2);
plot(g, exp(-(log(g) - ml).^2 / (2 * sl^2)) ./ (g * sl * sqrt(2 * pi)), 'LineWidth', 1.2);
u = (g - m) / b;  plot(g, exp(-u - exp(-u)) / b, 'LineWidth', 1.2);
xline(rating, '-', 'rating');
xlabel(lab);  ylabel('density');  title(ttl);  legend('years', 'normal', 'lognormal', 'Gumbel', 'Location', 'best');
pq = ((1:n)' - 0.5) / n;  zq = -sqrt(2) * erfcinv(2 * pq);
axes(a2);  plot(zq, sort(x), 'o', zq, mu + sd * zq, '-', zq, exp(ml + sl * zq), '--');
xlabel('normal quantile');  ylabel(lab);  title('Q-Q: normal (line), lognormal (dashed)');  grid on;
axes(a3);  gq = -log(-log(pq));  plot(gq, sort(x), 'o', gq, m + b * gq, '-');
xlabel('Gumbel quantile');  ylabel(lab);  title('Q-Q: Gumbel');  grid on;
end
