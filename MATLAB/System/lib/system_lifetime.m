function Life = system_lifetime(C, seed, n_years, slow_layer)
%SYSTEM_LIFETIME  Weather, PV and village demand for one lifetime, year by year.
%   Life = system_lifetime(C, seed, n_years, slow_layer)
%   C           from system_setup, with C.cfg.hh_seed set (the same village every year)
%   seed        lifetime number 1, 2, ...; year y uses system_year seed
%               10000 + (seed - 1) * n_years + y, apart from the rating years (1001 ...)
%   n_years     years (default 10)
%   slow_layer  as in system_year (default true)
%
%   No array size, no battery: PV is per kW of array, so one lifetime can be run with any
%   array and battery (run_lifetime). Series are single precision, one value per minute,
%   local clock time; 10 years is 5.26 million minutes, about 130 MB in all.
%
%   Life  .P1      PV output of a 1 kW array [W]
%         .L, .Lc  total and critical demand [W]
%         .G, .T_amb, .T_cell, .Wspd   irradiance, ambient and cell temperature, wind
%         .mon, .doy, .kbar_day        per day
%         .seed, .seeds, .n_years, .nd (days per year), .site
%
%   Each year starts its own temperature and cloud series (system_year), so weather
%   persistence does not carry across New Year.
if nargin < 3 || isempty(n_years),    n_years = 10;     end
if nargin < 4 || isempty(slow_layer), slow_layer = true; end
nd = 365;  nY = nd * 1440;  n = n_years * nY;
Life.seed = seed;  Life.n_years = n_years;  Life.nd = nd;  Life.site = C.site.name;
Life.seeds = 10000 + (seed - 1) * n_years + (1:n_years);
[Life.P1, Life.L, Life.Lc, Life.G, Life.T_amb, Life.T_cell, Life.Wspd] = deal(zeros(n, 1, 'single'));
[Life.mon, Life.doy, Life.kbar_day] = deal(zeros(n_years * nd, 1));

for y = 1:n_years
    Yr = system_year(C, nd, Life.seeds(y), slow_layer);
    s = (y - 1) * nY + (1:nY);
    Life.P1(s)     = Yr.P1;
    Life.L(s)      = Yr.Dm.total;
    Life.Lc(s)     = Yr.Dm.critical;
    Life.G(s)      = Yr.G;
    Life.T_amb(s)  = Yr.T_amb;
    Life.T_cell(s) = Yr.T_cell;
    Life.Wspd(s)   = Yr.Wspd;
    d = (y - 1) * nd + (1:nd);
    Life.mon(d) = Yr.mon;  Life.doy(d) = Yr.doy;  Life.kbar_day(d) = Yr.kbar_day;
end
end
