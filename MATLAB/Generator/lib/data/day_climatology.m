function C = day_climatology(D, n)
%DAY_CLIMATOLOGY  Weather statistics for one day of year, across all years.
%
%   C = day_climatology(D, n)
%
%   Uses a +/- 5 day window, so each statistic comes from roughly eleven
%   samples per year rather than one. Without this the standard deviations
%   are too noisy to use.
%
%   Fields: Tmean, Tmax, Tmin, Tsd, Wmean, Wsd

halfWin = 5;
d = mod(D.n - n + 182, 365) - 182;            % signed offset, wraps at year end
s = abs(d) <= halfWin;

C.Tmean = mean(D.T2M(s),     'omitnan');
C.Tmax  = mean(D.T2M_MAX(s), 'omitnan');
C.Tmin  = mean(D.T2M_MIN(s), 'omitnan');
C.Tsd   = std( D.T2M(s),     'omitnan');
C.Wmean = mean(D.WS2M(s),    'omitnan');
C.Wsd   = std( D.WS2M(s),    'omitnan');
end
