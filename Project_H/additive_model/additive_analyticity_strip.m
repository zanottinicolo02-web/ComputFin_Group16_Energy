function [pPlus, pMinus] = additive_analyticity_strip(eta, k, alpha, scale)
% ADDITIVE_ANALYTICITY_STRIP Analyticity strip boundaries (-p+, p-) (Eqs. 30-31).
%
%   [pPlus, pMinus] = additive_analyticity_strip(eta, k, alpha)
%   [pPlus_t, pMinus_t] = additive_analyticity_strip(eta, k, alpha, scale)
%
%   For the standardized variable z (scale = 1, default):
%     p^{+-} = +-eta + sqrt(eta^2 + 2*(1 - alpha)/k)
%   For f_t = scale * z (with scale = sigma_t * sqrt(t)):
%     p_t^{+-} = p^{+-} / scale
%
%   The characteristic function is analytic for Im(u) in (-pPlus, pMinus).

if nargin < 3 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 4 || isempty(scale)
    scale = 1.0;
end

if k <= 0
    pPlus  = inf(size(scale));
    pMinus = inf(size(scale));
    return;
end

rad = sqrt(eta.^2 + 2 * (1 - alpha) ./ k);
pPlus  = ( eta + rad) ./ scale;
pMinus = (-eta + rad) ./ scale;
end
