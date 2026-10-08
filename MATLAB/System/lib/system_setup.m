function C = system_setup(siteName, N, tier_share, start_date)
%SYSTEM_SETUP  Everything a system run needs that does not change between years.
%   C = system_setup(siteName, N, tier_share, start_date)
%   Site, model parameters, NASA POWER data, clear-sky calibration, monthly kbar,
%   temperature persistence, demand settings and RAMP statistics. Pass C to
%   system_year to generate one year. Edit C.cfg (demand) or C.M (model) before that.
%   C.root is the project root; results are read from and written to C.root/Results.
C.root = setup_project;
C.site = config_site(siteName);
C.M    = config_model;
C.D    = fetch_power(C.site);
C.p    = calibrate_clearsky(C.D, C.site.lat, C.M.f_d);
C.kbar_month = mean_kc(C.D, C.site.lat, C.p);
C.temp_phi   = estimate_phi_T(C.D);                    % Malmo 0.83, Dodoma 0.85
cfg = village_config(siteName);                        % demand settings, same site
cfg.N = N;  cfg.tier_share = tier_share;  cfg.start_date = start_date;
C.cfg = cfg;
C.R   = load(which('ramp_tiers.mat'));                 % RAMP tier statistics
end
