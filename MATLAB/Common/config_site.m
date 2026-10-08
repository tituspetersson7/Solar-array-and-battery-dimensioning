function S = config_site(name)
%CONFIG_SITE  Named site definitions, shared by the generator and the demand model.
%
%   S = config_site('malmo')
%
%   Fields: name, lat, lon [deg], utc (standard-time offset from UTC [h]),
%           dst (true if the site uses summer time), yr0, yr1 (NASA POWER period)
%   Add a site here rather than editing coordinates in the scripts.

switch lower(name)
    case 'malmo'
        S = struct('name','Malmo',  'lat', 55.60, 'lon', 13.00, 'utc', 1, 'dst', true);
    case 'dodoma'
        S = struct('name','Dodoma', 'lat', -6.17, 'lon', 35.74, 'utc', 3, 'dst', false);
    case 'niamey'
        S = struct('name','Niamey', 'lat', 13.50, 'lon',  2.10, 'utc', 1, 'dst', false);
    case 'madzivazido'
        S = struct('name','madzivazido', 'lat', -17.63, 'lon', 28.51, 'utc', 2, 'dst', false);
    otherwise
        error('config_site:unknown', 'Unknown site "%s".', name);
end

S.yr0 = 2005;        % NASA POWER climatology period
S.yr1 = 2024;
end
