%% TEST_SURROGATE  Smoke test: one year per tier at Malmo and Dodoma, compared with RAMP targets.
clear; clc;
addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
S = load('ramp_tiers.mat');
nd = 364; doy = (1:nd)'; dt = double(mod(doy - 1 + 6, 7) >= 5);   % 2023-01-01 was a Sunday
rng(1);
sites = {'malmo', 'dodoma'};
for s = 1:numel(sites)
    st = config_site(sites{s});
    [M, off] = dark_awake_mask(st.lat, st.lon, st.utc, st.dst, doy, S.wake_min, S.bed_min);
    fprintf('%s: dark-awake hours/day Jan %.1f, Jul %.1f, clock-solar offset Jan %.0f min, Jul %.0f min\n', ...
        st.name, sum(M(1:31*1440))/31/60, sum(M(181*1440+1:212*1440))/31/60, off(1), off(190*1440));
    for tier = 1:5
        tic; L = household_surrogate(S, tier, dt, M); el = toc;
        E = reshape(L, 1440, nd, 4); Eday = squeeze(sum(E, 1)) / 60e3;       % [nd x 4] kWh
        tgt = squeeze(mean(S.Emean(tier, :, :), 2))';
        fprintf('  tier %d: kWh/day light %.3f | phone %.3f (RAMP %.3f) | cooking %.3f (%.3f) | other %.3f (%.3f) | peak %.0f W | %.2f s\n', ...
            tier, mean(Eday(:,1)), mean(Eday(:,2)), tgt(1), mean(Eday(:,3)), tgt(2), mean(Eday(:,4)), tgt(3), max(sum(L,2)), el);
    end
end
