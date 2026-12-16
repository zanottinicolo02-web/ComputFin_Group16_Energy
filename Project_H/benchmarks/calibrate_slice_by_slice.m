function res = calibrate_slice_by_slice(surf, alpha, eta0, k0, opts)
% CALIBRATE_SLICE_BY_SLICE Slice-by-slice calibration: one (eta_t, k_t) pair per expiry (Point x).
%
%   res = calibrate_slice_by_slice(surf, alpha, eta0, k0, opts)
%
%   For each calibrated expiry separately, imposes sigma_t = sigma_t^ATM / I0(eta_t, k_t)
%   (matching ATM vol exactly on every slice, cf. Figs. 7-10 of Baviera & Massaria 2026)
%   and minimizes the L2 price distance (Eq. 20) on that expiry's OTM options (|x| <= 30).

if nargin < 2 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 3 || isempty(eta0)
    eta0 = -0.5;
end
if nargin < 4 || isempty(k0)
    k0 = 0.8;
end
if nargin < 5 || isempty(opts)
    opts = struct();
end

calibOTM = surf.calibOTM;
expTbl   = surf.calibExpiries;
nExp     = height(expTbl);

etaSlice   = zeros(nExp, 1);
kSlice     = zeros(nExp, 1);
I0Slice    = zeros(nExp, 1);
sigSlice   = zeros(nExp, 1);
rmseSlice  = zeros(nExp, 1);
nOptSlice  = zeros(nExp, 1);
modelPrices = zeros(height(calibOTM), 1);

tStart = tic;
for i = 1:nExp
    code = expTbl.CODE(i);
    mask = (calibOTM.CODE == code);
    subOTM = calibOTM(mask, :);
    nOptSlice(i) = height(subOTM);

    cRes = calibrate_cascade(subOTM, eta0, k0, alpha, opts);
    etaSlice(i)  = cRes.eta;
    kSlice(i)    = cRes.k;
    I0Slice(i)   = cRes.I0;
    sigSlice(i)  = expTbl.sigmaATM(i) / cRes.I0;
    rmseSlice(i) = cRes.rmseFinal;
    modelPrices(mask) = cRes.modelPrices;
end
elapsed = toc(tStart);

resid = calibOTM.PRICE - modelPrices;
rmseTotal = sqrt(mean(resid.^2));

sliceTbl = table( ...
    expTbl.CODE, expTbl.t, nOptSlice, etaSlice, kSlice, I0Slice, sigSlice, rmseSlice, ...
    'VariableNames', {'CODE','t','nOTM','eta','k','I0','sigma_t','RMSE'} ...
);

res = struct( ...
    'alpha', alpha, ...
    'rmseFinal', rmseTotal, ...
    'elapsedTime', elapsed, ...
    'slices', sliceTbl, ...
    'modelPrices', modelPrices, ...
    'resid', resid ...
);
end
