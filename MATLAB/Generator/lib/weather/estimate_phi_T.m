function [phi, phi_month] = estimate_phi_T(D)
%ESTIMATE_PHI_T  Day-to-day persistence of daily-mean temperature anomalies.
%
%   [phi, phi_month] = estimate_phi_T(D)
%
%   D          NASA POWER table from fetch_power
%   phi        lag-1 autocorrelation of the standardised daily T2M anomaly,
%              (T2M - Tmean(n)) / Tsd(n) with the climatology of day_climatology
%   phi_month  12 x 1, the same per calendar month (pairs starting in that month)
%
%   This is the persistence gen_temp_series needs for its AR(1) anomaly.

n  = min(D.n, 365);
Tm = zeros(365, 1);  Ts = Tm;
for d = 1:365
    C = day_climatology(D, d);  Tm(d) = C.Tmean;  Ts(d) = C.Tsd;
end
z  = (D.T2M - Tm(n)) ./ Ts(n);
z1 = [z(2:end); NaN];
ok = [days(diff(D.date)) == 1; false] & ~isnan(z) & ~isnan(z1);

c = corrcoef(z(ok), z1(ok));  phi = c(1, 2);
mo = month(D.date);  phi_month = zeros(12, 1);
for m = 1:12
    s = ok & mo == m;  c = corrcoef(z(s), z1(s));  phi_month(m) = c(1, 2);
end
end
