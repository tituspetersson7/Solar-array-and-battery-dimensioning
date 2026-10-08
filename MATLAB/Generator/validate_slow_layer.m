%% VALIDATE_SLOW_LAYER  Daily clear-sky index: slow layer vs monthly kbar vs NASA
%
%  100 simulated years per site, through the full cloud chain (wind-coupled
%  persistence, gen_cloud_day), so the daily index checked is the one that
%  reaches the PV model: sum(G)/sum(Gc) per day. The same days are also
%  generated with the monthly kbar (slow layer off), for reference.
%  Prints the tables of the report (daily mean, spread, lag-1 autocorrelation,
%  runs of dark days) and saves cache/slow_layer_results.mat; view_slow_layer
%  then draws the figures. Takes a few minutes.
clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%% ------------------------------------------------------------ inputs
siteNames = {'malmo', 'dodoma'};
ny    = 100;                      % simulated years per site
M     = config_model;
t_s   = (0 : 1/60 : 24 - 1/60)';
edges = 0:0.02:1.4;  ctr = edges(1:end-1) + 0.01;  dx = 0.02;  nb = numel(ctr);
names = month_names();
n  = repmat((1:365)', ny, 1);  nd = numel(n);
mo = repmat(month(datetime(2023,1,1) + days((0:364)')), ny, 1);
res = struct();
%% ------------------------------------------------------------ generate
for si = 1:numel(siteNames)
    S = config_site(siteNames{si});  D = fetch_power(S);
    p = calibrate_clearsky(D, S.lat, M.f_d);
    [km, kN] = mean_kc(D, S.lat, p);  moN = month(D.date);
    tic;
    [kb, info] = gen_kbar_series(D, S.lat, p, n, 100 + si);
    [kr, ko] = deal(zeros(nd, 1));  [H, Ho] = deal(zeros(12, nb));
    for d = 1:nd
        gc = clearsky(t_s, n(d), S.lat, p);
        w  = gen_wind_day(D, n(d), t_s, 1e7*si + 10*d + 1);
        Ts = min(max(M.T_ref * M.W_ref ./ w, M.T_smooth_min), M.T_smooth_max);
        sd = 1e7*si + 10*d + 2;
        [W, mu, sg] = hs_states_safe(kb(d));                 % slow layer on
        [g, kc] = gen_cloud_day(gc, W, mu, sg, Ts, sd);
        kr(d) = sum(g) / sum(gc);  H(mo(d), :) = H(mo(d), :) + histcounts(kc(gc > 0), edges);
        [W, mu, sg] = hs_states(km(mo(d)));                  % slow layer off
        [g, kc] = gen_cloud_day(gc, W, mu, sg, Ts, sd);
        ko(d) = sum(g) / sum(gc);  Ho(mo(d), :) = Ho(mo(d), :) + histcounts(kc(gc > 0), edges);
    end
    fprintf('%s: %d days generated in %.0f s\n', S.name, 2*nd, toc);
    res(si).S = S;  res(si).km = km;  res(si).kN = kN;  res(si).moN = moN;
    res(si).kb = kb;  res(si).kr = kr;  res(si).ko = ko;  res(si).H = H;  res(si).Ho = Ho;
    res(si).info = info;  res(si).nyN = numel(unique(year(D.date)));
end
%% ------------------------------------------------------------ statistics
fprintf('\nCriteria: mean within 1 %%, std within 10 %%, lag-1 autocorrelation within 0.1\n');
for si = 1:numel(res)
    r = res(si);  thr = zeros(12, 1);
    fprintf('\n%s   phi (normal scores, whole year) %.2f; by season %.2f to %.2f\n', r.S.name, ...
            r.info.phi_all, min(r.info.phi), max(r.info.phi));
    fprintf('%-4s | %6s %6s %6s %6s | %6s %6s %6s %8s | %5s %5s %5s | %6s %6s | %s\n', 'Mon', ...
        'NASA', 'gen', 'err%', 'clamp%', 'NASAsd', 'gen sd', 'err%', 'mon sd', ...
        'NASAr', 'gen r', 'mon r', 'TVslow', 'TVmon', 'pass');
    nfail = 0;
    for m = 1:12
        a = r.kN(r.moN == m);  b = r.kr(mo == m);  thr(m) = prc(a, 25);
        e1 = 100 * (mean(b) / mean(a) - 1);
        ec = 100 * (mean(min(max(a, 0.05), 1)) / mean(a) - 1);   % effect of the clamp alone
        e2 = 100 * (std(b) / std(a) - 1);
        rN = lagm(r.kN, r.moN, m);  rG = lagm(r.kr, mo, m);  rO = lagm(r.ko, mo, m);
        [W, mu, sg] = hs_states(r.km(m));  pm = hs_pdf(ctr, W, mu, sg);  pm = pm / (sum(pm) * dx);
        tvN = 0.5 * sum(abs(r.H(m, :)  / sum(r.H(m, :))  / dx - pm)) * dx;
        tvO = 0.5 * sum(abs(r.Ho(m, :) / sum(r.Ho(m, :)) / dx - pm)) * dx;
        ok = [abs(e1) < 1, abs(e2) < 10, abs(rG - rN) < 0.1];
        flag = 'ok';
        if ~all(ok), tags = {'MEAN','STD','LAG1'};  flag = strjoin(tags(~ok), '+');  nfail = nfail + 1; end
        fprintf('%-4s | %6.3f %6.3f %+6.2f %+6.1f | %6.3f %6.3f %+6.0f %8.3f | %5.2f %5.2f %5.2f | %6.3f %6.3f | %s\n', ...
            names{m}, mean(a), mean(b), e1, ec, std(a), std(b), e2, std(r.ko(mo == m)), ...
            rN, rG, rO, tvN, tvO, flag);
    end
    fprintf('months failing: %d of 12\n', nfail);
    % runs of dark days: daily index below the month's NASA 25th percentile
    dN = r.kN < thr(r.moN);  dG = r.kr < thr(mo);  dO = r.ko < thr(mo);
    L = {drun(dN), drun(dG), drun(dO)};  dk = {dN, dG, dO};
    lbl = {'NASA', 'slow', 'monthly'};  yrs = [r.nyN ny ny];
    fprintf('Runs of dark days (below the month''s NASA 25th percentile):\n');
    fprintf('  %-8s %6s %8s %8s %6s\n', '', 'dark%', 'mean len', '>=3 /yr', 'max');
    for j = 1:3
        fprintf('  %-8s %5.0f%% %8.2f %8.1f %6d\n', lbl{j}, 100*mean(dk{j}), mean(L{j}), ...
                sum(L{j} >= 3)/yrs(j), max([L{j}; 0]));
    end
    res(si).L = L;  res(si).thr = thr;
end
%% ------------------------------------------------------------ save, then plot
save(fullfile(generator_dir, 'cache', 'slow_layer_results.mat'), ...
     'res', 'ny', 'mo', 'edges', 'ctr', 'dx', 'names');
view_slow_layer;

%% ------------------------------------------------------------ helpers
function q = prc(x, pct)
x = sort(x(~isnan(x)));  q = x(max(1, ceil(pct / 100 * numel(x))));
end

function L = drun(dark)
% lengths of runs of true values
e = diff([0; dark(:); 0]);  L = find(e == -1) - find(e == 1);
end

function r = lagm(k, m, mm)
% lag-1 autocorrelation of daily anomalies (from the month mean), pairs inside month mm
mm12 = accumarray(m, k, [12 1], @mean);  a = k - mm12(m);
s = find(m(1:end-1) == mm & m(2:end) == mm);
x = a(s);  y = a(s + 1);  x = x - mean(x);  y = y - mean(y);
r = sum(x .* y) / sqrt(sum(x.^2) * sum(y.^2));
end
