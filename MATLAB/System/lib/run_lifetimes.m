function R = run_lifetimes(C, lives, S, n_workers, label)
%RUN_LIFETIMES  run_lifetime over many lifetimes, with a line printed after each one.
%   R = run_lifetimes(C, lives, S, n_workers, label)
%   lives      lifetime numbers
%   S          run_lifetime settings; S.kWp should be set, so every lifetime has the same array
%   n_workers  0 = serial (default); > 0 = parfor (needs the Parallel Computing Toolbox)
%   label      text at the start of each line (default '')
%   R          struct array of run_lifetime results, in the order of lives
%
%   After each lifetime: its requirement, and with a finite battery whether it passed;
%   the running pass rate; time used and estimated time left. In parallel the lines come
%   in the order the lifetimes finish.
if nargin < 4 || isempty(n_workers), n_workers = 0; end
if nargin < 5, label = ''; end
n = numel(lives);  rows = cell(n, 1);  t0 = tic;
progress('init', n, label, isfield(S, 'E_bess') && isfinite(S.E_bess));
if n_workers == 0
    for j = 1:n
        r = run_lifetime(C, lives(j), S);
        rows{j} = r;
        progress('tick', summary(r));
    end
else
    q = parallel.pool.DataQueue;
    afterEach(q, @(m) progress('tick', m));
    parfor (j = 1:n, n_workers)
        r = run_lifetime(C, lives(j), S);
        rows{j} = r;
        send(q, summary(r));
    end
end
R = [rows{:}]';
fprintf('%s%d lifetimes in %s\n', label, n, fmt_duration(toc(t0)));
end

% ======================================================================== local functions
function progress(cmd, a, b, c)
persistent n done passed t0 label finite
if strcmp(cmd, 'init')
    n = a;  label = b;  finite = c;  done = 0;  passed = 0;  t0 = tic;
    return
end
m = a;  done = done + 1;
el = toc(t0);  left = el / done * (n - done);
line = sprintf('%s[%*d/%d] life %5d  E_req %7.1f kWh (crit %6.1f)  P %5.1f kW', ...
               label, numel(num2str(n)), done, n, m.seed, m.E_req, m.E_req_crit, m.P_dis);
if finite
    passed = passed + m.pass;
    if m.pass, v = 'PASS'; else, v = 'FAIL'; end
    line = [line sprintf('  %s  unserved crit %6.2f kWh, deferrable served %5.1f %%, min SOC %.2f | pass %d/%d (%.1f %%)', ...
            v, m.E_unserved_crit, 100 * m.served_deferrable, m.soc_min, passed, done, 100 * passed / done)];
end
fprintf('%s  %4.0f s | %s done, ~%s left\n', line, m.time, fmt_duration(el), fmt_duration(left));
end

function m = summary(r)
m = struct('seed', r.seed, 'E_req', r.E_req, 'E_req_crit', r.E_req_crit, 'P_dis', r.P_dis, ...
           'time', r.time, 'pass', false, 'E_unserved_crit', NaN, 'served_deferrable', NaN, 'soc_min', NaN);
if isfield(r, 'pass')
    m.pass = r.pass;  m.E_unserved_crit = r.E_unserved_crit;
    m.served_deferrable = r.served_deferrable;  m.soc_min = r.soc_min;
end
end
