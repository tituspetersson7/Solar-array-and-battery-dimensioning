function [W, mu, sigma] = hs_states(kbar)
%HS_STATES  Three-state sky parameters from the mean clear-sky index.
%
%   [W, mu, sigma] = hs_states(kbar)
%
%   Hollands & Suehrcke (2013), Eqs. (8)-(13).
%
%   kbar  mean clear-sky index for the period [-]
%   W     [W1 W2 W3], fraction of daylight time in each state
%   mu    [mu1 mu2 mu3], nominal means of the truncated normals
%   sigma [s1 s2 s3],    nominal standard deviations
%
%   State 1 = clear sky, 2 = sun unobstructed with cloud elsewhere,
%   3 = sun obstructed.
%
%   Note: the correlations were fitted for kbar > 0.5. Below that they are
%   extrapolations; Malmo winter months fall in that range.

if kbar > 0.63
    W1 = -1.289 + 2.54*kbar - 0.671*kbar^2;
else
    W1 = 0.076*kbar + 0.00052;
end
W3 = 1.724 - 2.495*kbar + 1.661*kbar^2 - 0.86*kbar^3;

W1 = min(max(W1, 0), 1);
W3 = min(max(W3, 0), 1);
W2 = 1 - W1 - W3;

if W2 < 0                      % keep the weights a valid partition
    s = W1 + W3;  W1 = W1/s;  W3 = W3/s;  W2 = 0;
end

W     = [W1 W2 W3];
mu    = [1.00, 1.04, 0.1205 + 0.3341*kbar];
sigma = [0.027, 0.115, 0.131/kbar];
end
