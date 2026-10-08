function [kbar_month, kbar_day] = mean_kc(D, lat, p, verbose)
%MEAN_KC  Mean clear-sky index from NASA POWER data and the clear-sky model.
%
%   [kbar_month, kbar_day] = mean_kc(D, lat, p)
%   ...                    = mean_kc(D, lat, p, true)     % print the table
%
%   kbar_day    measured daily irradiation over modelled clear-sky daily
%               irradiation, one value per row of D
%   kbar_month  12 x 1, mean clear-sky index per calendar month
%
%   Daily totals cover daylight only, so this is an energy-weighted mean.
%   Hollands & Suehrcke weight every minute equally; the two differ
%   slightly, because bright midday minutes carry more energy.

if nargin < 4 || isempty(verbose), verbose = false; end

dt_h = 10/60;
t_s  = (0 : dt_h : 24 - dt_h)';

Ec = zeros(365,1);                              % modelled clear-sky totals
for n = 1:365
    Ec(n) = sum(clearsky(t_s, n, lat, p)) * dt_h / 1000;
end

nn       = min(D.n, 365);
kbar_day = D.G_all ./ Ec(nn);
kbar_day(Ec(nn) < 0.05) = NaN;                  % undefined in polar night

kbar_month = accumarray(month(D.date), kbar_day, [12 1], ...
                        @(x) mean(x, 'omitnan'));

if ~verbose, return; end

fprintf('\n%-5s %8s %8s %8s %8s\n', 'Month', 'kbar', 'W1', 'W2', 'W3');
names = month_names();
for k = 1:12
    W = hs_states(kbar_month(k));
    fprintf('%-5s %8.3f %8.3f %8.3f %8.3f\n', names{k}, kbar_month(k), W);
end
end
