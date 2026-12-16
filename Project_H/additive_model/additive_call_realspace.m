function price = additive_call_realspace(x, t, sigma_t, eta, k, alpha, B0, optType)
% ADDITIVE_CALL_REALSPACE European call/put price via real-space formula (Eq. 9).
%
%   price = additive_call_realspace(x, t, sigma_t, eta, k, alpha, B0, optType)
%
%   Computes:
%     C(x, t) = B0 * sigma_t * sqrt(t) * E[ c_b(y + eta*(G - 1), sqrt(G)) ]
%   where y = x / (sigma_t * sqrt(t)) and G has Laplace exponent psi(u; k, alpha):
%     - alpha = 1/2 : G ~ InverseGaussian(mean=1, shape=1/k)
%     - alpha = 0   : G ~ Gamma(shape=1/k, scale=k)
%
%   Uses the log-substitution G = exp(v) so the integrand has rapid decay
%   at both v -> -inf and v -> +inf, yielding ~1e-13 accuracy via integral().

if nargin < 6 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 7 || isempty(B0)
    B0 = 1.0;
end
if nargin < 8 || isempty(optType)
    optType = 'C';
end

if alpha ~= 0.5 && alpha ~= 0
    error('additive_call_realspace:UnsupportedAlpha', ...
        'Closed-form density of G is supported for alpha = 0.5 (NIG) and alpha = 0 (VG).');
end

scale = sigma_t * sqrt(t);
yAll = double(x) / scale;

if k == 0
    callNorm = bachelier_norm_call(yAll, 1.0);
else
    callNorm = zeros(size(yAll));
    logPdfV = make_log_G_pdf_v(k, alpha);
    [vMin, vMax] = get_v_bounds(k, alpha);

    for idx = 1:numel(yAll)
        yi = yAll(idx);
        integrand = @(v) bachelier_norm_call(yi + eta * (exp(v) - 1), exp(0.5 * v)) ...
            .* exp(logPdfV(v));
        callNorm(idx) = integral(integrand, vMin, vMax, ...
            'AbsTol', 1e-13, 'RelTol', 1e-12);
    end
end

callPrice = B0 .* scale .* callNorm;
if ischar(optType) || (isstring(optType) && isscalar(optType))
    ot = upper(char(optType));
    if strcmp(ot, 'P')
        price = callPrice + B0 .* x;
    elseif strcmp(ot, 'OTM')
        price = callPrice + B0 .* x .* (x < 0);
    else
        price = callPrice;
    end
else
    isPut = upper(string(optType)) == "P";
    price = callPrice + B0 .* x .* isPut;
end
end

function logPdfV = make_log_G_pdf_v(k, alpha)
% Log-density of V = log(G): f_V(v) = f_G(exp(v)) * exp(v)
if alpha == 0.5
    % IG(1, 1/k): f_V(v) = (1/sqrt(2*pi*k)) * exp(-v/2 - 2*sinh(v/2)^2 / k)
    c0 = -0.5 * log(2 * pi * k);
    logPdfV = @(v) c0 - 0.5 * v - (2 / k) * (sinh(0.5 * v).^2);
else
    % Gamma(1/k, k): f_V(v) = exp(v/k - exp(v)/k - (1/k)*log(k) - gammaln(1/k))
    invK = 1 / k;
    c0 = -invK * log(k) - gammaln(invK);
    logPdfV = @(v) c0 + invK * (v - exp(v));
end
end

function [vMin, vMax] = get_v_bounds(k, alpha)
% Tight, safe integration bounds where f_V(v) < 1e-30 outside [vMin, vMax]
if alpha == 0.5
    % 2*sinh(v/2)^2 / k ~ 60 => |v| ~ 2*asinh(sqrt(30*k))
    halfW = max(8.0, 2.2 * asinh(sqrt(35 * k)) + 4.0);
    vMin = -halfW;
    vMax =  halfW;
else
    % Gamma(1/k, k): mode at v=0; left tail exp(v/k) ~ e^-60 => vMin ~ -60*k
    % right tail exp(-e^v/k) ~ e^-60 => vMax ~ log(60*k + 40)
    vMin = -max(12.0, 65 * k);
    vMax =  max(6.0, log(65 * k + 50));
end
end
