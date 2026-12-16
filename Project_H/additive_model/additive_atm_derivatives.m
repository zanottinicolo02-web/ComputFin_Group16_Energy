function [I0, I0p, I0pp] = additive_atm_derivatives(eta, k, alpha)
% ADDITIVE_ATM_DERIVATIVES Compute I0, I0', I0'' via Eq. (14) (Proposition 2.8).
%
%   [I0, I0p, I0pp] = additive_atm_derivatives(eta, k, alpha)
%
%   Computes:
%     I0   = sqrt(2*pi) * E[ c_b(eta*(G - 1), sqrt(G)) ]
%     I0'  = -sqrt(pi/2) * E[ erf((eta/sqrt(2)) * (1 - G)/sqrt(G)) ]
%     I0'' = sqrt(2*pi) * E[ (1/sqrt(G)) * phi(eta*(1 - G)/sqrt(G)) ] - 1/I0
%   for alpha = 1/2 (NIG) and alpha = 0 (VG), using log-substitution G = exp(v).

if nargin < 3 || isempty(alpha)
    alpha = 0.5;
end

if k == 0
    I0   = 1.0;
    I0p  = 0.0;
    I0pp = 0.0;
    return;
end

if alpha == 0.5
    c0 = -0.5 * log(2 * pi * k);
    logPdfV = @(v) c0 - 0.5 * v - (2 / k) * (sinh(0.5 * v).^2);
    halfW = max(8.0, 2.2 * asinh(sqrt(35 * k)) + 4.0);
    vMin = -halfW;
    vMax =  halfW;
elseif alpha == 0
    invK = 1 / k;
    c0 = -invK * log(k) - gammaln(invK);
    logPdfV = @(v) c0 + invK * (v - exp(v));
    vMin = -max(12.0, 65 * k);
    vMax =  max(6.0, log(65 * k + 50));
else
    error('additive_atm_derivatives:UnsupportedAlpha', ...
        'Supported values of alpha are 0.5 (NIG) and 0 (VG).');
end

sqrt2Pi = sqrt(2 * pi);

% I0 = sqrt(2*pi) * E[ c_b(eta*(G - 1), sqrt(G)) ]
fI0 = @(v) bachelier_norm_call(eta * (exp(v) - 1), exp(0.5 * v)) .* exp(logPdfV(v));
I0 = sqrt2Pi * integral(fI0, vMin, vMax, 'AbsTol', 1e-13, 'RelTol', 1e-12);

if nargout >= 2
    % I0' = -sqrt(pi/2) * E[ erf( (eta/sqrt(2)) * (1 - G)/sqrt(G) ) ]
    % Note: (1 - exp(v))/exp(v/2) = -2*sinh(v/2)
    fI0p = @(v) erf(-sqrt(2) * eta * sinh(0.5 * v)) .* exp(logPdfV(v));
    I0p = -sqrt(pi / 2) * integral(fI0p, vMin, vMax, 'AbsTol', 1e-13, 'RelTol', 1e-12);
end

if nargout >= 3
    % I0'' = sqrt(2*pi) * E[ (1/sqrt(G)) * phi(eta*(1 - G)/sqrt(G)) ] - 1/I0
    % Since sqrt(2*pi)*phi(z) = exp(-0.5*z^2) and (1-G)/sqrt(G) = -2*sinh(v/2):
    % sqrt(2*pi) * (1/sqrt(G)) * phi(eta*(1-G)/sqrt(G)) = exp(-0.5*v - 2*eta^2*sinh(v/2)^2)
    fI0pp = @(v) exp(-0.5 * v - 2 * (eta^2) * (sinh(0.5 * v).^2) + logPdfV(v));
    I0pp = integral(fI0pp, vMin, vMax, 'AbsTol', 1e-13, 'RelTol', 1e-12) - 1 / I0;
end
end
