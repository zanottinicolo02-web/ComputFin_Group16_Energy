function res = initial_guess_tails(allOTM, alpha, chiThreshold)
% INITIAL_GUESS_TAILS Initial guess for (eta, k) from the smile wings (Point v).
%
%   res = initial_guess_tails(allOTM, alpha, chiThreshold)
%
%   From Proposition 2.9:
%     I_hat(chi)^2 / |chi| -> beta^{+-} = 1 / (2 * I0 * p^{+-})  as chi -> +-inf
%   Estimates beta^+ (chi >= chiThreshold) and beta^- (chi <= -chiThreshold)
%   by linear regression of I_hat^2 on |chi|, both with and without intercept.
%   Inverts p^{+-}(eta, k) to (eta, k):
%     1) Neglecting I0 (setting I0 = 1):
%          p^{+-} = 1 / (2*beta^{+-}), eta = (p^+ - p^-)/2, k = 2*(1-alpha)/(p^+ * p^-)
%     2) Exact inversion via ONE 1D root search in s = I0:
%          Note p^+/p^- = beta^-/beta^+ is independent of I0.
%          Let pTilde^{+-} = 1/(2*beta^{+-}) = I0 * p^{+-}.
%          Then eta(s) = (pTilde^+ - pTilde^-)/(2*s), k(s) = 2*(1-alpha)*s^2/(pTilde^+*pTilde^-),
%          and we solve I0(eta(s), k(s)) - s = 0 with fzero.

if nargin < 2 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 3 || isempty(chiThreshold)
    chiThreshold = 1.0;
end

chi  = allOTM.chi;
Ihat = allOTM.Ihat;
Y    = Ihat.^2;

idxR = (chi >=  chiThreshold);
idxL = (chi <= -chiThreshold);

XR = abs(chi(idxR)); YR = Y(idxR);
XL = abs(chi(idxL)); YL = Y(idxL);

% Regression WITH intercept: Y = c + beta * |chi|
[betaPlus_int,  cPlus,  R2Plus_int]  = ols_with_intercept(XR, YR);
[betaMinus_int, cMinus, R2Minus_int] = ols_with_intercept(XL, YL);

% Regression WITHOUT intercept: Y = beta * |chi|
[betaPlus_noint,  R2Plus_noint]  = ols_no_intercept(XR, YR);
[betaMinus_noint, R2Minus_noint] = ols_no_intercept(XL, YL);

% Invert both regressions (approx I0=1 and exact 1D root search)
inv_withInt = invert_betas(betaPlus_int,   betaMinus_int,   alpha);
inv_noInt   = invert_betas(betaPlus_noint, betaMinus_noint, alpha);

res = struct( ...
    'chiThreshold', chiThreshold, ...
    'nRight', sum(idxR), ...
    'nLeft',  sum(idxL), ...
    'maxChiRight', max(XR), ...
    'maxChiLeft',  max(XL), ...
    'withIntercept', struct( ...
        'betaPlus', betaPlus_int, 'cPlus', cPlus, 'R2Plus', R2Plus_int, ...
        'betaMinus', betaMinus_int, 'cMinus', cMinus, 'R2Minus', R2Minus_int, ...
        'approx', inv_withInt.approx, ...
        'exact',  inv_withInt.exact ...
    ), ...
    'noIntercept', struct( ...
        'betaPlus', betaPlus_noint, 'R2Plus', R2Plus_noint, ...
        'betaMinus', betaMinus_noint, 'R2Minus', R2Minus_noint, ...
        'approx', inv_noInt.approx, ...
        'exact',  inv_noInt.exact ...
    ) ...
);
end

function [slope, intercept, R2] = ols_with_intercept(x, y)
X = [ones(numel(x), 1), x(:)];
b = X \ y(:);
intercept = b(1);
slope     = b(2);
yhat = X * b;
R2 = 1 - sum((y(:) - yhat).^2) / sum((y(:) - mean(y(:))).^2);
end

function [slope, R2] = ols_no_intercept(x, y)
x = x(:); y = y(:);
slope = (x' * y) / (x' * x);
yhat = slope * x;
R2 = 1 - sum((y - yhat).^2) / sum((y - mean(y)).^2);
end

function out = invert_betas(betaPlus, betaMinus, alpha)
% 1) Approximation neglecting I0 (I0 = 1)
pTildePlus  = 1 / (2 * betaPlus);
pTildeMinus = 1 / (2 * betaMinus);

etaApprox = 0.5 * (pTildePlus - pTildeMinus);
kApprox   = 2 * (1 - alpha) / (pTildePlus * pTildeMinus);

approx = struct('eta', etaApprox, 'k', kApprox, 'I0', 1.0, ...
    'pPlus', pTildePlus, 'pMinus', pTildeMinus);

% 2) Exact inversion: solve I0(eta(s), k(s)) - s = 0 in scalar s = I0
if betaPlus <= 0 || betaMinus <= 0
    exact = struct('eta', NaN, 'k', NaN, 'I0', NaN, 'pPlus', NaN, 'pMinus', NaN, 'residual', NaN);
    out = struct('approx', approx, 'exact', exact);
    return;
end

etaOfS = @(s) 0.5 * (pTildePlus - pTildeMinus) ./ s;
kOfS   = @(s) 2 * (1 - alpha) * (s.^2) ./ (pTildePlus * pTildeMinus);
fRoot  = @(s) additive_atm_derivatives(etaOfS(s), kOfS(s), alpha) - s;

% Find bracket [sLo, sHi] with fRoot(sLo) > 0 and fRoot(sHi) < 0
sLo = 0.2;
while fRoot(sLo) <= 0 && sLo > 1e-4
    sLo = sLo * 0.5;
end
sHi = 1.5;
while fRoot(sHi) >= 0 && sHi < 100
    sHi = sHi * 2.0;
end

fOpts = optimset('TolX', 1e-12);
sStar = fzero(fRoot, [sLo, sHi], fOpts);

etaEx = etaOfS(sStar);
kEx   = kOfS(sStar);
I0Ex  = additive_atm_derivatives(etaEx, kEx, alpha);
[pP, pM] = additive_analyticity_strip(etaEx, kEx, alpha, 1.0);

exact = struct( ...
    'eta', etaEx, ...
    'k', kEx, ...
    'I0', I0Ex, ...
    'pPlus', pP, ...
    'pMinus', pM, ...
    'ratio_pPlus_pMinus', pP / pM, ...
    'ratio_betaMinus_betaPlus', betaMinus / betaPlus, ...
    'residual', abs(I0Ex - sStar) ...
);

out = struct('approx', approx, 'exact', exact);
end
