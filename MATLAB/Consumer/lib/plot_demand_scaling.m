function plot_demand_scaling(S, ttl)
%PLOT_DEMAND_SCALING  Relative spread against N with the fitted Equation (22).
%   Call after opening a figure. Points below S.Nfit_min (not used in the fit) are
%   drawn hollow, and the fitted curve is drawn only over the fitted range. The legend
%   gives rho with its 95 % bootstrap interval when available, and says so when the
%   fit has no floor, is floor only, or puts N* beyond the largest village simulated.
if nargin < 2, ttl = ''; end
if isfield(S, 'Nfit_min'), Nmin = S.Nfit_min; else, Nmin = 1; end
used = S.N >= Nmin;  i0 = find(used, 1);  Nmax = max(S.N);
Nf = logspace(log10(S.N(i0)), log10(Nmax * 3), 100)';
mk = {'o', 's', '^'};  hold on;
hs = gobjects(1, 3);
for k = 1:3
    hs(k) = plot(S.N(used), S.cv(used, k), mk{k}, 'MarkerSize', 7, 'LineWidth', 1.2);
    col = get(hs(k), 'Color');
    set(hs(k), 'MarkerFaceColor', col);
    if any(~used)
        plot(S.N(~used), S.cv(~used, k), mk{k}, 'MarkerSize', 7, 'LineWidth', 1.2, 'Color', col);
    end
    plot(Nf, sqrt(S.a(k) ./ Nf + S.b(k)), '-', 'Color', col);
end
hr = plot(Nf, S.cv(i0, 1) * sqrt(S.N(i0) ./ Nf), 'k:');
set(gca, 'XScale', 'log', 'YScale', 'log');  grid on;
xlabel('Households N');  ylabel('Relative spread about the expected curve');
lab = cell(1, 3);
for k = 1:3
    r = S.resolution{k};
    if S.b(k) == 0
        lab{k} = sprintf('%s: no floor up to N = %d', r, Nmax);
    elseif S.a(k) == 0
        lab{k} = sprintf('%s: floor only, spread flat in N', r);
    else
        if isfield(S, 'rho_ci')
            rs = sprintf('\\rho = %.3f [%.3f, %.3f]', S.rho(k), S.rho_ci(k, 1), S.rho_ci(k, 2));
        else
            rs = sprintf('\\rho = %.3f', S.rho(k));
        end
        if S.Nstar(k) > Nmax
            ns = sprintf('N^* > %d (extrapolated)', Nmax);
        else
            ns = sprintf('N^* = %.0f', S.Nstar(k));
        end
        lab{k} = sprintf('%s: %s, %s', r, rs, ns);
    end
end
legend([hs, hr], [lab, {'N^{-1/2}'}], 'Location', 'southwest');
title(ttl);
end
