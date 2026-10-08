function p = hs_pdf(kc, W, mu, sigma)
%HS_PDF  Three-state probability density of the clear-sky index.
p = zeros(size(kc));
for i = 1:3
    % area of the untruncated normal above zero, used to renormalise
    A   = 1 - 0.5*(1 + erf((0 - mu(i)) / (sigma(i)*sqrt(2))));
    pi_ = exp(-0.5*((kc - mu(i))/sigma(i)).^2) / (sigma(i)*sqrt(2*pi)) / A;
    pi_(kc < 0) = 0;
    p = p + W(i) * pi_;
end
end