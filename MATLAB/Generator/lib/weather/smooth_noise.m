function y = smooth_noise(N, tau)
%SMOOTH_NOISE  Unit-variance noise with a correlation time of tau samples.
%
%   A plain filter() would ramp up from zero over the first tau samples.
%   Here the series is padded, smoothed, then trimmed, so there is no
%   start-up transient.

e = randn(N + 4*tau, 1);
y = movmean(e, tau);
y = y(2*tau + (1:N));
y = y / std(y);
end
