%% VALIDATE_TEMP_SERIES  Check the continuous temperature series (Section 3.4)
%
%  What is tested: does gen_temp_series, which runs as one continuous series,
%    1. keep the spread of daily means at the NASA value sigma_T(n)?
%    2. reproduce the measured day-to-day persistence phi_T?
%    3. remove the jump at midnight that the old day-by-day generator has?
%  Ten simulated years per run, three runs (seeds) per site. Prints the numbers
%  for Section 4.2.
clear; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
sites = {'malmo', 'dodoma'};  ny = 10;  seeds = 1:3;

for s = 1:numel(sites)
    site = config_site(sites{s});  D = fetch_power(site);
    n = repmat((1:365)', ny, 1);  nd = numel(n);
    Tm = zeros(365, 1);  Ts = Tm;
    for d = 1:365, C = day_climatology(D, d);  Tm(d) = C.Tmean;  Ts(d) = C.Tsd; end
    phi = estimate_phi_T(D);
    fprintf('\n%s: persistence measured in NASA POWER, phi_T = %.2f\n', site.name, phi);

    % ---- the continuous series, three independent runs
    for sd = seeds
        X  = reshape(gen_temp_series(D, n, phi, sd), 1440, nd);         % minutes x days
        an = (mean(X, 1)' - Tm(n)) ./ Ts(n);                            % standardised daily-mean anomaly
        c  = corrcoef(an(1:end-1), an(2:end));
        fprintf('  run %d: spread of daily means = %.2f x sigma_T | lag-1 = %.2f | step across midnight %.3f K, between minutes %.3f K\n', ...
                sd, std(an), c(1, 2), mean(abs(X(1, 2:end) - X(end, 1:end-1))), mean(mean(abs(diff(X, 1, 1)))));
    end

    % ---- the old generator, one day at a time, for comparison
    t_s = (0:1439)' / 60;  Xo = zeros(1440, nd);
    for d = 1:nd, Xo(:, d) = gen_temp_ambient(D, n(d), t_s, 1e5 + d); end
    fprintf('  day-by-day generator: step across midnight %.2f K\n', mean(abs(Xo(1, 2:end) - Xo(end, 1:end-1))));
end
