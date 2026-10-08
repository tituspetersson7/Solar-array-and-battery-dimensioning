function D = fetch_power(S)
%FETCH_POWER  Daily solar, temperature and wind data from NASA POWER.
%
%   D = fetch_power(S)          S from config_site
%
%   Columns: date, n (day of year), G_all, G_clr, kappa, T2M, T2M_MAX,
%            T2M_MIN, WS2M
%
%   kappa = G_all/G_clr, the clear-sky index of Hollands & Suehrcke. NOT
%   NASA's ALLSKY_KT, which divides by top-of-atmosphere radiation.
%
%   Cached under <project>/cache. The file name carries a version tag;
%   bump VER if the requested parameter list changes.

VER = 'v2';
cacheDir = fullfile(generator_dir, 'cache');
if ~isfolder(cacheDir), mkdir(cacheDir); end
cacheFile = fullfile(cacheDir, sprintf('power_%s_%.2f_%.2f_%d_%d.mat', ...
                     VER, S.lat, S.lon, S.yr0, S.yr1));

if isfile(cacheFile)
    load(cacheFile, 'D');
    fprintf('Cached NASA data: %s (%d-%d)\n', S.name, S.yr0, S.yr1);
    return
end

url = sprintf(['https://power.larc.nasa.gov/api/temporal/daily/point?' ...
    'parameters=ALLSKY_SFC_SW_DWN,CLRSKY_SFC_SW_DWN,T2M,T2M_MAX,T2M_MIN,WS2M' ...
    '&community=RE&longitude=%.4f&latitude=%.4f' ...
    '&start=%d0101&end=%d1231&format=JSON'], S.lon, S.lat, S.yr0, S.yr1);

fprintf('Querying NASA POWER for %s (can take a minute)...\n', S.name);
raw = webread(url, weboptions('Timeout', 300, 'ContentType', 'json'));
P   = raw.properties.parameter;

keys = fieldnames(P.ALLSKY_SFC_SW_DWN);       % 'x20100101', ...
date = datetime(erase(keys, 'x'), 'InputFormat', 'yyyyMMdd');
getv = @(F) cellfun(@(k) F.(k), keys);

G_all   = getv(P.ALLSKY_SFC_SW_DWN);
G_clr   = getv(P.CLRSKY_SFC_SW_DWN);
T2M     = getv(P.T2M);
T2M_MAX = getv(P.T2M_MAX);
T2M_MIN = getv(P.T2M_MIN);
WS2M    = getv(P.WS2M);

% NASA marks missing data with -999
G_all(G_all < -900)     = NaN;   G_clr(G_clr < -900)     = NaN;
T2M(T2M < -900)         = NaN;   T2M_MAX(T2M_MAX < -900) = NaN;
T2M_MIN(T2M_MIN < -900) = NaN;   WS2M(WS2M < -900)       = NaN;

% Convert irradiation to kWh/m^2/day if NASA reported MJ/m^2/day.
try
    u = raw.parameters.CLRSKY_SFC_SW_DWN.units;
    if contains(lower(u), 'mj'), G_all = G_all/3.6;  G_clr = G_clr/3.6; end
catch
    warning('Could not read units from the NASA response.');
end

kappa = G_all ./ G_clr;
kappa(G_clr < 0.05) = NaN;                    % undefined in polar night

n = day(date, 'dayofyear');
D = table(date, n, G_all, G_clr, kappa, T2M, T2M_MAX, T2M_MIN, WS2M);

save(cacheFile, 'D');
fprintf('  %d days retrieved and cached.\n', height(D));
end
