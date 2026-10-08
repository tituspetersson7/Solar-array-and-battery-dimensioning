%% VALIDATE_DEMAND_SCALING  Measure rho, N* and kappa_N from generated demand
%
%  Three village types per site:
%    tier3, tier5 : all households identical, as Equation (22) assumes -> the test
%    mixed        : default tier shares, only at sizes where the shares give whole
%                   households (multiples of 20), so every size has exactly the same
%                   composition and Equation (22) applies over the whole range
%  Every realisation gets its own weather year. Spread is measured about the expected
%  curve (ensemble mean per calendar day); the old per-month reference is printed next
%  to it for comparison. Every household is generated individually (n_exact = Inf), so
%  small and large villages come from the same generator; the aggregate path and the
%  mean-only refrigerators beyond n_exact are not used here.
%
%  Also reports the energy breakdown of a tier-3 village of 100, per weather year,
%  for the fan share quoted in the validation of aggregation (Sec. 4.7).
%
%  run_scaling = false : only the weather and the energy breakdown (a few minutes);
%                        nothing is saved and no figures are overwritten.
%  run_scaling = true  : the full scaling test as well (several hours); saves
%                        Results/DemandScaling.mat and the DemandScaling figures.
clear; close all; clc;
run_scaling = false;

addpath(fileparts(fileparts(mfilename('fullpath'))));  root = setup_project;
figdir = fullfile(root, 'Consumer', 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

sites      = {'dodoma', 'malmo'};
N_single   = [1 3 10 30 100 300];
N_mixed    = [20 40 60 100 200 300];               % 5 % and 15 % of these are whole numbers
scenarios  = {'tier3', [0 0 1 0 0],                  N_single;     % name, tier shares, sizes
              'tier5', [0 0 0 0 1],                  N_single;
              'mixed', [0.10 0.30 0.40 0.15 0.05],  N_mixed};
nd         = 365;  start_date = [2023 1 1];  seed = 1;
nrep       = 10;                                  % realisations = weather years per N
nboot      = 1000;

R = load(which('ramp_tiers.mat'));
Out = struct();
for s = 1:numel(sites)
    site = config_site(sites{s});  D = fetch_power(site);
    dn = datenum(start_date) + (0:nd-1)';  dv = datevec(dn);
    doy = dn - datenum(dv(:,1), 1, 1) + 1;  nclim = min(doy, 365);
    phi_T = estimate_phi_T(D);

    cfg0 = village_config(sites{s});  cfg0.start_date = start_date;
    cfg0.n_exact = Inf;               % every household through the surrogate: one method at every N
    [~, off] = dark_awake_mask(cfg0.lat, cfg0.lon, cfg0.utc, cfg0.dst, doy, R.wake_min, R.bed_min);
    T_amb = cell(1, nrep);                                        % one weather year per realisation
    for r = 1:nrep
        T_amb{r} = solar_to_clock(gen_temp_series(D, nclim, phi_T, seed * 1e6 + 9e5 + r), off);
    end

    %% ------------------------------------------------ energy breakdown of a tier-3 village
    cfg = cfg0;  cfg.tier_share = [0 0 1 0 0];  cfg.N = 100;
    Eb = [];
    for r = 1:nrep
        rng(100 + r);  Dk = village_demand(R, cfg, T_amb{r});
        Ek = sum(double(Dk.comp), 1);                             % energy per component, one year
        if isempty(Eb), Eb = zeros(nrep, numel(Ek)); end
        Eb(r, :) = Ek / sum(Ek);
    end
    iF = strcmp(Dk.names, 'fans');
    fprintf('\n%s, tier-3 village of 100, share of annual energy over %d weather years:\n', site.name, nrep);
    for j = 1:numel(Dk.names)
        if max(Eb(:, j)) > 0
            fprintf('  %-14s %5.1f %%   (range %4.1f-%4.1f %%)\n', Dk.names{j}, ...
                    100 * mean(Eb(:, j)), 100 * min(Eb(:, j)), 100 * max(Eb(:, j)));
        end
    end
    fprintf('  -> fans: %.0f %% of energy\n', 100 * mean(Eb(:, iF)));
    Out.(sites{s}).tier3_share = array2table(Eb, 'VariableNames', Dk.names);

    if ~run_scaling, continue; end

    %% ------------------------------------------------ scaling test
    for c = 1:size(scenarios, 1)
        cfg = cfg0;  cfg.tier_share = scenarios{c, 2};  Ns = scenarios{c, 3};
        whole = Ns(:) * cfg.tier_share(:)';
        if any(abs(whole(:) - round(whole(:))) > 1e-9)
            error('%s: tier shares do not give whole households at every N.', scenarios{c, 1});
        end
        fprintf('\n%s, %s village: %d sizes x %d weather years ...\n', site.name, scenarios{c, 1}, numel(Ns), nrep);
        SS = demand_scaling(R, cfg, T_amb, Ns, nrep, {'total', 'critical'}, min(Ns), nboot);
        St = SS(1);  Sc = SS(2);                       % both loads from the same villages
        Out.(sites{s}).(scenarios{c, 1}) = struct('total', St, 'critical', Sc, 'tier_share', scenarios{c, 2});

        fprintf('  N    spread (min / hour / day)    kappa_N\n');
        fprintf('%5d   %6.3f  %6.3f  %6.3f      %5.2f\n', [St.N St.cv St.kappa]');
        for L = {St, Sc}
            S = L{1};
            fprintf('  %s load\n', S.load);
            for k = 1:3
                fprintf(['    %-6s  rho = %.3f [%.3f, %.3f]   N* = %7.1f [%7.1f, %7.1f]   %-10s' ...
                         '| month ref: rho = %.3f, N* = %.1f\n'], S.resolution{k}, S.rho(k), S.rho_ci(k, :), ...
                        S.Nstar(k), S.Nstar_ci(k, :), S.shape{k}, S.monthref.rho(k), S.monthref.Nstar(k));
            end
        end
        figure;  plot_demand_scaling(St, sprintf('%s, %s village, total demand', site.name, scenarios{c, 1}));
        exportgraphics(gcf, fullfile(figdir, sprintf('DemandScaling_%s_total_%s.pdf', scenarios{c, 1}, site.name)), 'ContentType', 'vector');
        figure;  plot_demand_scaling(Sc, sprintf('%s, %s village, critical load', site.name, scenarios{c, 1}));
        exportgraphics(gcf, fullfile(figdir, sprintf('DemandScaling_%s_critical_%s.pdf', scenarios{c, 1}, site.name)), 'ContentType', 'vector');
    end

    cfg = cfg0;  cfg.tier_share = scenarios{3, 2};  cfg.N = 100;  rng(7);
    Dm = village_demand(R, cfg, T_amb{1});
    fprintf('\n  mixed village of 100: N_eff = %.1f; %.0f %% of households use half the energy\n', Dm.Neff, 100 * Dm.share_half);
    Out.(sites{s}).Neff = Dm.Neff;  Out.(sites{s}).share_half = Dm.share_half;
end
if run_scaling
    save(fullfile(root, 'Results', 'DemandScaling.mat'), 'Out');
end
