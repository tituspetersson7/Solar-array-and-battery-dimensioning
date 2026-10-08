function p = calibrate_clearsky(D, lat, f_d, verbose)
%CALIBRATE_CLEARSKY  Fit tau_bar, dtau and n_0 to NASA POWER clear-sky data.
%
%   p = calibrate_clearsky(D, lat, f_d)
%   p = calibrate_clearsky(D, lat, f_d, true)     % print and plot
%
%   Daily clear-sky irradiation is averaged by day of year into 365
%   targets; the three parameters minimise the summed squared relative
%   error. f_d is held fixed, as daily totals do not constrain the shape
%   of the diurnal curve.

if nargin < 4 || isempty(verbose), verbose = false; end

G_sc = 1367;
dt   = 10/60;                          % 10-minute steps are enough for totals
t_s  = (0:dt:24-dt)';
nn   = (1:365)';

target = accumarray(min(D.n, 365), D.G_clr, [365 1], @(x) mean(x,'omitnan'));

% All 365 days evaluated at once, as a 144 x 365 matrix.
dec   = 23.45 * sind(360*(284 + nn')/365);
omega = 15 * (t_s - 12);
cosz  = sind(dec).*sind(lat) + cosd(dec).*cosd(lat).*cosd(omega);
up    = cosz > 0;
cosz  = max(cosz, 0);
m     = zeros(size(cosz));  m(up) = min(1./cosz(up), 38);

    function E = daily(q)
        tau = min(max(q(1) - q(2)*cosd(360*(nn' - q(3))/365), 0.05), 0.99);
        G   = G_sc * cosz .* (f_d + (1 - f_d) * tau.^m);
        G(~up) = 0;
        E   = (sum(G, 1) * dt / 1000)';             % kWh/m^2, 365 x 1
    end
    function err = cost(q)
        ok  = target > 0.05;                        % skip polar-night days
        r   = daily(q)./target - 1;
        err = sum(r(ok).^2);
    end

q = fminsearch(@cost, [0.65, 0.15, 180], ...
               optimset('Display','off','MaxFunEvals',4000));
q(3) = mod(q(3), 365);
if q(2) < 0                  % a negative amplitude is the same curve shifted
    q(2) = -q(2);  q(3) = mod(q(3) + 182.5, 365);
end

p = struct('tau_bar', q(1), 'dtau', q(2), 'n_0', q(3), 'f_d', f_d);

if ~verbose, return; end

E  = daily(q);
mo = month(datetime(2023,1,1) + days(nn-1));
fprintf('\nClear-sky fit: tau_bar %.3f   dtau %.3f   n_0 %.0f   (f_d %.3f fixed)\n', ...
        p.tau_bar, p.dtau, p.n_0, f_d);
fprintf('%-5s %9s %9s %8s\n', 'Month', 'Model', 'NASA', 'Err %');
names = month_names();
for k = 1:12
    s = mo == k & target > 0.05;
    em = mean(E(s));  en = mean(target(s));
    fprintf('%-5s %9.2f %9.2f %+8.1f\n', names{k}, em, en, 100*(em-en)/en);
end

figure;
plot(nn, target, '.', nn, E, '-', 'LineWidth', 1.2);
xlabel('Day of year'); ylabel('Clear-sky daily total [kWh/m^2]');
legend('NASA POWER','Model','Location','north'); grid on;
title(sprintf('Clear-sky calibration, lat %.2f\\circ', lat));
end
