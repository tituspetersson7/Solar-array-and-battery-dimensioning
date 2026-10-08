function S = demand_scaling(R, cfg, T_amb, Ns, nrep, which_load, Nfit_min, nboot)
%DEMAND_SCALING  Measure how demand variability falls with the number of households.
%   S = demand_scaling(R, cfg, T_amb, Ns, nrep, which_load, Nfit_min, nboot)
%
%   For each N in Ns, generates nrep villages and measures the relative spread of the
%   aggregate about its EXPECTED daily curve at 1 min, 1 h and 1 day. Fits
%   Equation (eq:cv-corr),  CV^2(N) = a/N + b,  with a, b >= 0, giving rho = b/(a+b)
%   and N* = a/b at each resolution, with bootstrap intervals, and records the
%   peak-to-mean ratio kappa_N (eq:peaktomean).
%
%   Reference curve (what the spread is measured about):
%     S          : the mean over the nrep realisations for the same calendar day. The
%                  realisations have independent weather years and households, so this
%                  is the climatological expectation; its own sampling error is removed
%                  exactly by the factor nrep/(nrep-1). Deterministic calendar effects
%                  (day length, DST, seasonal temperature trend) are in the reference and
%                  weather anomalies are not, so b measures shared WEATHER variability.
%     S.monthref : the old reference, each realisation's own mean curve per month and
%                  day type, kept for comparison. It counts deterministic within-month
%                  change (sunset drift, DST step, seasonal trend) as shared variability,
%                  and removes each realisation's monthly weather anomaly.
%
%   T_amb       ambient temperature in clock time: a CELL of vectors, one independent
%               weather year per realisation (needs numel(T_amb) >= nrep)
%   which_load  'total' (default), 'critical', or a cell such as {'total','critical'}:
%               several loads are measured from the SAME villages in one pass, and S is
%               then a struct array, S(1) for the first load and so on
%   Nfit_min    fit only points with N >= Nfit_min (default 1)
%   nboot       bootstrap resamples of the realisations, for intervals (default 1000)
%
%   The spread is a ratio of means over realisations, mean(var)/mean(m)^2, which is the
%   quantity the equation describes; a mean of ratios is biased when m varies.
%   cfg.n_exact is passed through unchanged: set it to Inf to generate every household
%   individually (the aggregate path of village_demand changes the spread with N).
if nargin < 6 || isempty(which_load), which_load = 'total'; end
if nargin < 7 || isempty(Nfit_min), Nfit_min = 1; end
if nargin < 8 || isempty(nboot), nboot = 1000; end
if ~iscell(T_amb), T_amb = {T_amb}; end
loads = cellstr(which_load);  nL = numel(loads);
if nrep < 2, error('demand_scaling: nrep >= 2 is needed for the ensemble reference.'); end
if numel(T_amb) < nrep
    warning('demand_scaling:weather', ['%d weather years for %d realisations: repeated ' ...
            'years put part of the weather into the reference and lower b.'], numel(T_amb), nrep);
end
res = {'minute', 'hour', 'day'};  blk = [1 60 1440];  Ns = Ns(:);  nN = numel(Ns);
num_e = zeros(nN, 3, nrep, nL);  num_m = num_e;   % mean-square block deviation, per realisation
mr = zeros(nN, nrep, nL);  kap = mr;
for j = 1:nN
    t0 = tic;
    Xs = cell(nrep, nL);  Msum = cell(1, nL);  Msum(:) = {0};
    for r = 1:nrep
        T = T_amb{mod(r - 1, numel(T_amb)) + 1};  nd = numel(T) / 1440;
        cfg.N = Ns(j);  rng(1000 * j + r);
        D = village_demand(R, cfg, T);
        dv = datevec(D.doy(:) + datenum(cfg.start_date(1), 1, 0));
        [~, ~, g] = unique([dv(:, 2), D.daytype(:)], 'rows');  % (month, day type) groups
        for q = 1:nL
            L = double(D.(loads{q}));  L = L(:);
            X = reshape(L, 1440, nd);
            mr(j, r, q) = mean(L);  kap(j, r, q) = max(L) / mean(L);
            M = zeros(size(X));                                 % old reference
            for u = 1:max(g)
                s = g == u;  M(:, s) = repmat(mean(X(:, s), 2), 1, sum(s));
            end
            num_m(j, :, r, q) = blockms(X - M, blk);
            Xs{r, q} = X;  Msum{q} = Msum{q} + X;
        end
    end
    if any(cellfun(@(x) ~isequal(size(x), size(Xs{1})), Xs(:)))
        error('demand_scaling: all realisations must cover the same calendar days.');
    end
    for q = 1:nL                                                % ensemble reference
        M = Msum{q} / nrep;
        for r = 1:nrep
            num_e(j, :, r, q) = blockms(Xs{r, q} - M, blk) * nrep / (nrep - 1);
        end
    end
    fprintf('    N = %4d: %d realisations in %.0f s\n', Ns(j), nrep, toc(t0));
end
use = Ns >= Nfit_min;
for q = 1:nL
    F = summarise(num_e(:, :, :, q), mr(:, :, q), Ns, use, nboot);
    F.N = Ns;  F.kappa = mean(kap(:, :, q), 2);  F.resolution = res;
    F.load = loads{q};  F.Nfit_min = Nfit_min;  F.nrep = nrep;
    F.n_weather = numel(T_amb);  F.ref = 'ensemble';
    if isfield(cfg, 'n_exact'), F.n_exact = cfg.n_exact; end
    F.monthref = summarise(num_m(:, :, :, q), mr(:, :, q), Ns, use, 0);
    F.monthref.ref = 'month x day type';  F.monthref.resolution = res;  F.monthref.N = Ns;
    F.m = mr(:, :, q);  F.num = num_e(:, :, :, q);              % raw, for re-fitting later
    S(q) = F; %#ok<AGROW>
end
end

% ------------------------------------------------------------------ helpers
function v = blockms(dev, blk)
v = zeros(1, numel(blk));
for k = 1:numel(blk)
    b = mean(reshape(dev, blk(k), []), 1);
    v(k) = mean(b .^ 2);
end
end

function F = summarise(num, mr, Ns, use, nboot)
cv2 = mean(num, 3) ./ mean(mr, 2) .^ 2;
[F.a, F.b] = fit22(cv2, Ns, use);
F.cv = sqrt(cv2);
[F.rho, F.Nstar] = derived(F.a, F.b);
F.shape = shape(F.a, F.b);
if nboot > 0          % resample realisations; realisation r has the same weather year
    nrep = size(num, 3);  rb = zeros(nboot, 3);  nb = rb;   % at every N, so r is
    st = rng;  rng(12345);                                  % resampled jointly across N
    for q = 1:nboot
        id = randi(nrep, 1, nrep);
        c2 = mean(num(:, :, id), 3) ./ mean(mr(:, id), 2) .^ 2;
        [a, b] = fit22(c2, Ns, use);
        [rb(q, :), nb(q, :)] = derived(a, b);
    end
    rng(st);
    F.rho_ci = [quant(rb, 0.025); quant(rb, 0.975)]';
    F.Nstar_ci = [quant(nb, 0.025); quant(nb, 0.975)]';
end
end

function [a, b] = fit22(cv2, Ns, use)
% weighted least squares on the relative error of CV^2, with a, b >= 0
a = zeros(3, 1);  b = a;
for k = 1:3
    A = [1 ./ Ns(use), ones(sum(use), 1)] ./ cv2(use, k);
    x = lsqnonneg(A, ones(sum(use), 1));
    a(k) = x(1);  b(k) = x(2);
end
end

function [rho, Nstar] = derived(a, b)
rho = b ./ (a + b);
Nstar = a ./ b;  Nstar(b == 0) = Inf;
end

function s = shape(a, b)
s = cell(3, 1);
for k = 1:3
    if b(k) == 0,     s{k} = 'no floor';          % pure 1/N over the fitted range
    elseif a(k) == 0, s{k} = 'floor only';        % spread does not fall with N
    else,             s{k} = 'a/N + b';
    end
end
end

function q = quant(x, p)
x = sort(x, 1);  n = size(x, 1);
q = x(max(1, min(n, round(p * (n - 1)) + 1)), :);
end
