function [phi, logPhi] = additive_char_func(u, sigma_s, s, eta, k, alpha)
% ADDITIVE_CHAR_FUNC Characteristic function phi_s(u) of f_s (Eq. 4).
%
%   [phi, logPhi] = additive_char_func(u, sigma_s, s, eta, k, alpha)
%
%   Computes:
%     ln phi_s(u) = psi(i*u*eta*scale + 0.5*u^2*scale^2; k, alpha) + i*u*eta*scale
%   where scale = sigma_s * sqrt(s).
%   Setting sigma_s = 1, s = 1 returns the characteristic function phi^(z)(u)
%   of the standardized random variable z = eta*(1 - G) - sqrt(G)*g (Lemma B.1).

if nargin < 6 || isempty(alpha)
    alpha = 0.5;
end

scale = sigma_s * sqrt(s);
if scale == 0
    logPhi = zeros(size(u));
    phi = ones(size(u));
    return;
end

v = u * scale;
arg = 1i * v * eta + 0.5 * (v.^2);
logPhi = tempered_stable_psi(arg, k, alpha) + 1i * v * eta;
phi = exp(logPhi);
end
