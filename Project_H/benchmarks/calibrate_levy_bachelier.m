function res = calibrate_levy_bachelier(surf, alpha, initParams, opts)
% CALIBRATE_LEVY_BACHELIER Calibrate the global 3-parameter Levy Bachelier model (Eq. 23)
%   on the entire option surface (Point x).
%
%   res = calibrate_levy_bachelier(surf, alpha, initParams, opts)
%
%   From Appendix A (Eq. 23 & p. 17), the Levy Bachelier model with global
%   parameters (sigmaHat, etaHat, kHat) has characteristic function at maturity t
%   identical to the additive Bachelier with:
%     sigma_t = sigmaHat,   eta_t = etaHat * sqrt(t),   k_t = kHat / t.
%   Minimizes total squared price error across all calibrated expiries
%   on OTM options with |x| <= 30 USD.

if nargin < 2 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 4 || isempty(opts)
    opts = struct();
end

calibOTM  = surf.calibOTM;
expTbl    = surf.calibExpiries;
nExp      = height(expTbl);

% Pre-split options by expiry for fast evaluation
expIdx = cell(nExp, 1);
for i = 1:nExp
    expIdx{i} = find(calibOTM.CODE == expTbl.CODE(i));
end

if nargin < 3 || isempty(initParams)
    sigma0 = median(expTbl.sigmaATM);
    initList = [ ...
        sigma0, -0.5, 0.5; ...
        sigma0,  0.0, 1.0; ...
        sigma0,  0.5, 0.5 ...
    ];
else
    initList = initParams(:)';
end

lb = [log(0.1),  -10, log(1e-3)];
ub = [log(200),   10, log(50)];

nFevals = 0;
tStart = tic;

bestCost = inf;
thetaStar = [log(initList(1,1)), initList(1,2), log(initList(1,3))];

if exist('lsqnonlin', 'file') == 2
    solver = 'lsqnonlin';
    lsqOpts = optimoptions('lsqnonlin', ...
        'Display', 'off', ...
        'FunctionTolerance', 1e-9, ...
        'StepTolerance', 1e-7, ...
        'OptimalityTolerance', 1e-7, ...
        'MaxFunctionEvaluations', 400);
    for sIdx = 1:size(initList, 1)
        th0 = [log(initList(sIdx, 1)), initList(sIdx, 2), log(initList(sIdx, 3))];
        [thCand, resnorm] = lsqnonlin(@residFun, th0, lb, ub, lsqOpts);
        if resnorm < bestCost
            bestCost = resnorm;
            thetaStar = thCand;
        end
    end
else
    solver = 'fminsearch';
    nmOpts = optimset('Display', 'off', 'TolX', 1e-6, 'TolFun', 1e-9, ...
        'MaxFunEvals', 1000, 'MaxIter', 600);
    for sIdx = 1:size(initList, 1)
        th0 = [log(initList(sIdx, 1)), initList(sIdx, 2), log(initList(sIdx, 3))];
        [thCand, fval] = fminsearch(@(th) sum(residFun(th).^2), th0, nmOpts);
        if fval < bestCost
            bestCost = fval;
            thetaStar = thCand;
        end
    end
end
elapsed = toc(tStart);

sigmaHat = exp(thetaStar(1));
etaHat   = thetaStar(2);
kHat     = exp(thetaStar(3));

[resid, modelPrices] = evalLevy(sigmaHat, etaHat, kHat);
rmseTotal = sqrt(mean(resid.^2));

% Per-expiry RMSE and model ATM vol
expRMSE   = zeros(nExp, 1);
expATMVol = zeros(nExp, 1);
for i = 1:nExp
    idx = expIdx{i};
    expRMSE(i) = sqrt(mean(resid(idx).^2));
    ti = expTbl.t(i);
    I0_i = additive_atm_derivatives(etaHat * sqrt(ti), kHat / ti, alpha);
    expATMVol(i) = sigmaHat * I0_i;
end

rmsePerExpiry = table(expTbl.CODE, expTbl.t, expTbl.nOTM30, expRMSE, expATMVol, ...
    'VariableNames', {'CODE','t','nOTM','RMSE','modelATMVol'});

res = struct( ...
    'sigmaHat', sigmaHat, ...
    'etaHat', etaHat, ...
    'kHat', kHat, ...
    'alpha', alpha, ...
    'rmseFinal', rmseTotal, ...
    'nFevals', nFevals, ...
    'elapsedTime', elapsed, ...
    'solver', solver, ...
    'modelPrices', modelPrices, ...
    'resid', resid, ...
    'rmsePerExpiry', rmsePerExpiry ...
);

    function r = residFun(th)
        nFevals = nFevals + 1;
        if any(th < lb) || any(th > ub)
            r = 1e6 * ones(height(calibOTM), 1);
            return;
        end
        r = evalLevy(exp(th(1)), th(2), exp(th(3)));
    end

    function [r, mPrices] = evalLevy(sigH, etaH, kH)
        mPrices = zeros(height(calibOTM), 1);
        fftOpts = struct('optType', 'OTM', 'M', 13);
        if alpha == 0
            fftOpts.M = 14;
        end
        for j = 1:nExp
            idx = expIdx{j};
            if isempty(idx)
                continue;
            end
            tj = expTbl.t(j);
            Bj = expTbl.B0(j);
            xj = calibOTM.x(idx);
            mPrices(idx) = bachelier_lewis_fft(xj, tj, sigH, etaH * sqrt(tj), kH / tj, alpha, Bj, fftOpts);
        end
        r = calibOTM.PRICE - mPrices;
    end
end
