function R = run_lifetime(C, life, S)
%RUN_LIFETIME  One lifetime of the whole system with an array and a battery.
%   R = run_lifetime(C, life, S)
%   C     from system_setup, with C.cfg.hh_seed set
%   life  a lifetime number (generated here with system_lifetime), a Life struct from
%         system_lifetime (the same weather and demand with different systems), or [] to
%         return only the sizes (R.kWp, R.E_bess, R.P_bess)
%   S     settings, all optional:
%     .kWp, .E_bess, .P_bess   array [kW], nominal capacity [kWh], power [kW]. Any left
%                empty (default) is taken from the saved design Results/SystemSizing_<site>.mat
%                if it was made for this village (C.cfg), model (C.M) and the sizing settings
%                in .sizing; otherwise size_system is run and the design saved.
%                E_bess = Inf: unlimited battery.
%     .sizing    settings passed to size_system (see there); a saved design is reused only if
%                every setting given here matches it
%     .site      name used in the result file (default lower(C.site.name))
%     .n_years, .slow_layer   when life is a number (default 10, true)
%     .eta_rt    round-trip efficiency, eta_c = eta_d = sqrt(eta_rt) (default 0.90)
%     .DOD       usable share of the capacity (default 0.90)
%     .c_rate    charging limit per kWh of nominal capacity, kW/kWh (default 0.5); P_bess
%                limits discharging only
%     .reserve   share of the usable capacity kept for critical load: below it the battery
%                serves critical deficits only and deferrable load is shed (default 0)
%     .soc0      state of charge at the start (default 1)
%     .keep      return minute series for plots or Simulink (default false)
%
%   1  The requirement. With an unlimited battery that starts full, the energy below full is
%          D = cummax(S) - S,   S = cumsum(eta_c Pnet+ dt - Pnet- dt / eta_d),
%      and its maximum is the usable capacity that serves every deficit (all demand, and
%      critical demand only as a lower bound). Independent of E_bess.
%   2  The system. With a finite E_bess the battery is run minute by minute: surplus charges
%      it up to full and up to c_rate x E_bess, the rest is spilled; deficits are served up to P_bess and
%      down to the DOD floor, deferrable load is shed first, and what is left is unserved.
%
%   R  .kWp, .E_bess, .P_bess, .S
%      .E_req, .E_req_crit, .E_req_year   usable capacity required [kWh]
%      .P_dis, .P_dis_crit, .P_dis_year   largest deficit [kW];  .P_ch  largest surplus
%      .when, .episode_days, .longest_days
%      .E_pv, .E_demand, .E_critical [kWh], .f_b (by month)
%      with a finite battery: .pass (no critical load unserved), .E_unserved,
%      .E_unserved_crit, .E_unserved_year [years x 2], .min_unserved_crit, .LOLP,
%      .served_deferrable, .E_spill, .E_throughput, .cycles, .soc_min, .soc_day
%      with keep: .Ppv, .Pnet, .P_batt, .soc, .unserved (single)
if nargin < 3, S = struct(); end
S = defaults(S, C);
t_start = tic;

% ---------------------------------------------------------------- sizes
if isempty(S.kWp) || isempty(S.E_bess) || isempty(S.P_bess)
    Z = system_design(C, S);  R.design = Z.design;
    if isempty(S.kWp),    S.kWp = Z.design.kWp; end
    if isempty(S.E_bess), S.E_bess = Z.design.E_nom * (1 + 1e-9); end
    if isempty(S.P_bess), S.P_bess = Z.design.P; end
end
R.kWp = S.kWp;  R.E_bess = S.E_bess;  R.P_bess = S.P_bess;  R.S = S;
if isempty(life), return, end
if isnumeric(life)
    Life = system_lifetime(C, life, S.n_years, S.slow_layer);
else
    Life = life;
end
nd = Life.nd;  n_years = Life.n_years;  nY = nd * 1440;  n = n_years * nY;  h = 1/60;
eta_c = sqrt(S.eta_rt);  eta_d = eta_c;
Ppv  = S.kWp * double(Life.P1);
L    = double(Life.L);  Lc = double(Life.Lc);
Pnet = Ppv - L;  Pnet_c = Ppv - Lc;
R.seed = Life.seed;

% ---------------------------------------------------------------- 1 requirement
[D, t_full] = below_full(Pnet, eta_c, eta_d);
Dc          = below_full(Pnet_c, eta_c, eta_d);
[R.E_req, k] = max(D);  R.E_req_crit = max(Dc);
R.E_req_year = [max(reshape(D, nY, n_years))' max(reshape(Dc, nY, n_years))'];
R.when = [ceil(k / nY), ceil((k - (ceil(k / nY) - 1) * nY) / 1440)];
R.episode_days = (k - t_full(k)) / 1440;
R.longest_days = max((1:n)' - t_full) / 1440;
R.P_dis = max(-Pnet) / 1000;  R.P_dis_crit = max(-Pnet_c) / 1000;  R.P_ch = max(Pnet) / 1000;
R.P_dis_year = [max(reshape(-Pnet, nY, n_years))' max(reshape(-Pnet_c, nY, n_years))'] / 1000;
R.E_pv = sum(Ppv) * h / 1000;  R.E_demand = sum(L) * h / 1000;  R.E_critical = sum(Lc) * h / 1000;
monm = repelem(Life.mon, 1440);
R.f_b = accumarray(monm, max(L - Ppv, 0), [12 1]) ./ max(accumarray(monm, L, [12 1]), eps);
clear D Dc t_full

% ---------------------------------------------------------------- 2 system with a finite battery
if isfinite(S.E_bess)
    Emax = S.E_bess;  Emin = (1 - S.DOD) * S.E_bess;
    Eres = Emin + S.reserve * S.DOD * S.E_bess;
    Pb   = S.P_bess * 1000;            % W, discharging limit
    Pc   = S.c_rate * S.E_bess * 1000; % W, charging limit
    ci   = eta_c * h / 1000;           % kWh stored per W of charging for one minute
    co   = h / (1000 * eta_d);         % kWh withdrawn per W delivered for one minute
    E = S.soc0 * Emax;
    soc = zeros(n, 1, 'single');  Pbat = zeros(n, 1, 'single');
    uns = zeros(n, 1);  unc = zeros(n, 1);  spill = 0;
    for k = 1:n
        x = Pnet(k);
        if x >= 0                      % surplus: charge
            p = min([x, Pc, (Emax - E) / ci]);
            E = E + p * ci;  spill = spill + (x - p);  Pbat(k) = -p;
        else                           % deficit: discharge
            need = -x;
            if E <= Eres, need = max(Lc(k) - Ppv(k), 0); end   % critical only
            p = min([need, Pb, (E - Emin) / co]);
            E = E - p * co;  Pbat(k) = p;
            u = -x - p;                % unserved, deferrable shed first
            uns(k) = u;  unc(k) = max(u - (L(k) - Lc(k)), 0);
        end
        soc(k) = E / Emax;
    end
    R.E_unserved = sum(uns) * h / 1000;  R.E_unserved_crit = sum(unc) * h / 1000;
    R.E_unserved_year = [sum(reshape(uns, nY, n_years))' sum(reshape(unc, nY, n_years))'] * h / 1000;
    R.min_unserved_crit = sum(unc > 1e-9);
    R.pass = R.min_unserved_crit == 0;
    R.LOLP = mean(uns > 1e-9);
    R.served_deferrable = 1 - sum(uns - unc) / max(sum(L - Lc), eps);
    R.E_spill = spill * h / 1000;
    R.E_throughput = sum(max(Pbat, 0)) * h / 1000;
    R.cycles = R.E_throughput / eta_d / (S.DOD * S.E_bess);
    R.soc_min = min(soc);
    R.soc_day = min(reshape(soc, 1440, []))';
    if S.keep, R.soc = soc;  R.P_batt = Pbat;  R.unserved = single(uns); end
end
if S.keep, R.Ppv = single(Ppv);  R.Pnet = single(Pnet); end
R.time = toc(t_start);
end

% ======================================================================== local functions
function [D, t_full] = below_full(Pnet, eta_c, eta_d)
% Energy below full of an unlimited battery that starts full, and the last minute it was full.
h = 1/60;  pos = Pnet > 0;
dS = zeros(size(Pnet));
dS(pos)  = eta_c * Pnet(pos) * h / 1000;
dS(~pos) = Pnet(~pos) * h / (1000 * eta_d);
S = cumsum(dS);
D = cummax(S) - S;
if nargout > 1
    n = numel(D);  full = D <= 1e-6;
    t_full = zeros(n, 1);  t_full(full) = find(full);  t_full = cummax(t_full);
end
end

function Z = system_design(C, S)
% The saved design if it was made for this village, model and the settings in S.sizing;
% otherwise a new one from size_system, saved over the old file.
f = fullfile(C.root, 'Results', sprintf('SystemSizing_%s.mat', S.site));
Sz = S.sizing;  Sz.eta_rt = S.eta_rt;  Sz.DOD = S.DOD;  Sz.slow_layer = S.slow_layer;
Sz.c_rate = S.c_rate;  Sz.site = S.site;
Z = [];  why = {'none saved'};
if isfile(f)
    Sv = load(f, 'Z');  P = Sv.Z;  why = {};
    if ~isequal(P.M, C.M), why{end+1} = 'model parameters'; end
    fn = union(fieldnames(P.cfg), fieldnames(C.cfg));
    for q = 1:numel(fn)
        a = []; b = [];
        if isfield(P.cfg, fn{q}), a = P.cfg.(fn{q}); end
        if isfield(C.cfg, fn{q}), b = C.cfg.(fn{q}); end
        if ~isequal(a, b), why{end+1} = sprintf('village cfg.%s', fn{q}); end %#ok<AGROW>
    end
    fs = setdiff(fieldnames(Sz), {'n_workers', 'nboot'});   % run settings, not design
    for q = 1:numel(fs)
        if ~isfield(P.settings, fs{q}) || ~isequal(P.settings.(fs{q}), Sz.(fs{q}))
            why{end+1} = sprintf('setting %s', fs{q}); %#ok<AGROW>
        end
    end
    if isempty(why), Z = P; end
end
if isempty(Z)
    fprintf('%s: system design out of date (%s): sizing array and battery again ...\n', ...
            C.site.name, strjoin(why, ', '));
    Z = size_system(C, Sz);
    if ~isfolder(fileparts(f)), mkdir(fileparts(f)); end
    save(f, 'Z', '-v7.3');
end
end

function S = defaults(S, C)
d = struct('kWp', [], 'E_bess', [], 'P_bess', [], 'sizing', struct(), ...
           'site', lower(C.site.name), 'n_years', 10, 'slow_layer', true, ...
           'eta_rt', 0.90, 'DOD', 0.90, 'c_rate', 0.5, 'reserve', 0, 'soc0', 1, 'keep', false);
S = fill_defaults(S, d);
end
