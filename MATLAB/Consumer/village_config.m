function cfg = village_config(site)
%VILLAGE_CONFIG Default settings for village_demand. Edit the returned struct.
%   cfg = village_config('malmo')   or   village_config('dodoma')
%   All numbers are PROVISIONAL assumptions; each is a single field to change.

% ---------------------------------------------------------------- village
cfg.N          = 100;                        % number of households
cfg.tier_share = [0.10 0.30 0.40 0.15 0.05]; % share of households in MTF tiers 1..5
cfg.start_date = [2023 1 1];                 % first simulated day (sets weekdays)

% ---------------------------------------------------------------- site (defined in config_site)
s = config_site(site);
cfg.lat = s.lat;  cfg.lon = s.lon;  cfg.utc = s.utc;  cfg.dst = s.dst;

% ---------------------------------------------------------------- ownership, per tier 1..5
% probability that a household of each tier owns the device. Cooling devices are only
% owned where the climate is hot, heating only where it is cold (climate gate below).
cfg.own.fridge  = [0 0 0.5 0.9 1.0];
cfg.own.freezer = [0 0 0   0.3 0.6];
cfg.own.fan     = [0 0.7 0.9 0.9 0.6];
cfg.own.ac      = [0 0 0   0   0.5];
cfg.own.heating = [0 0 0   0   1.0];        % electric heat pump; district-heated homes: set lower
cfg.climate_gate = true;   % cooling owned only if indoor T exceeds fan.T_on_mean on >10 % of days;
                           % heating only if the daily mean is below heating.T_bal on >10 % of days

cfg.base_W = [0 1 3 10 30];                  % standby/router per tier [W], always on

% ---------------------------------------------------------------- household behaviour
cfg.intensity_sigma = 0.4;                   % lognormal spread of household consumption level
cfg.p_leave  = 1/60;                         % daily probability a home household leaves
cfg.p_return = 1/3;                          % daily probability an away household returns

% ---------------------------------------------------------------- climate devices
cfg.indoor.tau_h   = 3;      % indoor temperature follows outdoor with this lag [h]
cfg.indoor.gain_K  = 2;      % indoor excess from sun, people, appliances [K]
cfg.indoor.T_heated = 20;    % indoor minimum in climates that need heating [C]

cfg.fridge  = struct('P_W', 100, 'E_kWh_yr', 250, 'k_per_K', 0.03, 'period_min', 40);
cfg.freezer = struct('P_W', 120, 'E_kWh_yr', 300, 'k_per_K', 0.03, 'period_min', 50);
cfg.fan     = struct('P_W', 50, 'n', [0 1 2 2 2], 'T_on_mean', 27, 'T_on_sd', 1);
cfg.ac      = struct('UA_W_per_K', 150, 'UA_cv', 0.3, 'T_set', 26, 'P_max_W', 1500, ...
                     'eer_ref', 3.5, 'eer_slope', 0.05);   % EER = eer_ref - eer_slope*(Tamb-27)
cfg.heating = struct('H_W_per_K', 150, 'H_cv', 0.3, 'T_bal', 15, 'tau_h', 24, ...
                     'P_max_W', 3000, 'cop0', 3.0, 'cop_slope', 0.08, 'cop_min', 1.5);
                     % COP = cop0 + cop_slope*Tamb; demand above P_max is met resistively

% ---------------------------------------------------------------- community infrastructure
cfg.pump        = struct('P_W', 0, 'start_h', 10, 'hours', 4);   % planned daily pumping
cfg.streetlight = struct('n', 0, 'P_W', 30);                     % on from dusk to dawn

% ---------------------------------------------------------------- dispatch classes
cfg.critical = {'lighting', 'phone', 'refrigeration', 'pump', 'streetlight'};

% ---------------------------------------------------------------- numerics
cfg.n_exact = 10;   % tiers with more households than this use the aggregate (Gaussian) path
end
