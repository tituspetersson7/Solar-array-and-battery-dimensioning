function [W, mu, sigma] = hs_states_safe(kbar)
%HS_STATES_SAFE  hs_states for a DAILY mean clear-sky index.
%
%   [W, mu, sigma] = hs_states_safe(kbar)
%
%   Hollands & Suehrcke fitted their correlations to monthly kbar above
%   about 0.5. Daily values go down to 0.05, and there the extrapolation
%   fails: sigma_3 = 0.131/kbar grows without bound, and a day meant to
%   have kbar = 0.1 comes out with a mean of 1.1.
%
%   kbar >= 0.5  identical to hs_states.
%   kbar <  0.5  weights from hs_states, clamped so 0 <= W1, W3 and
%                W1 + W3 <= 1, W2 = 1 - W1 - W3. The obstructed state keeps
%                the shape it has at kbar = 0.5 (sigma_3/mu_3 fixed), and
%                mu_3 is set so that the mean of the three-state density
%                equals kbar. sigma_3 is thereby capped at 0.131/0.5 = 0.262.

k_fit = 0.5;
[W, mu, sigma] = hs_states(kbar);
if kbar >= k_fit, return; end

W1 = max(W(1), 0);  W3 = max(W(3), 0);
s  = W1 + W3;  if s > 1, W1 = W1/s;  W3 = W3/s; end
W  = [W1, 1 - W1 - W3, W3];

[~, mu5, sg5] = hs_states(k_fit);
cv = sg5(3) / mu5(3);                              % shape of state 3 at kbar = 0.5
Phi = @(x) 0.5 * erfc(-x / sqrt(2));
phn = @(x) exp(-x.^2 / 2) / sqrt(2*pi);
tmean = @(m, sd) m + sd .* phn(m ./ sd) ./ Phi(m ./ sd);   % normal truncated at 0

g   = tmean(1, cv);                                % state-3 mean per unit mu_3
m12 = W(1) * tmean(mu(1), sigma(1)) + W(2) * tmean(mu(2), sigma(2));
mu(3)    = max((kbar - m12) / max(W(3) * g, eps), 0.005);
sigma(3) = cv * mu(3);
end
