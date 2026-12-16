function [distVal, rmse, resid, modelPrices, I0] = calibration_objective(eta, k, calibOTM, alpha, fftOpts)
% CALIBRATION_OBJECT Cascade calibration Step-3 objective d(eta, k) (Eq. 20).
%
%   [distVal, rmse, resid, modelPrices, I0] = calibration_objective(eta, k, calibOTM, alpha, fftOpts)
%
%   Computes the L2 squared price distance on OTM options:
%     d(eta, k) = sum_i [ O^mkt(x_i, t_i) - B0_i * sigma_{t_i}^ATM * sqrt(t_i) * O_mod(chi_i; eta, k) ]^2
%   using ONE Fast Fourier Transform across all expiries simultaneously.

if nargin < 4 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 5 || isempty(fftOpts)
    fftOpts = struct();
end

if k <= 0 || ~isfinite(eta) || ~isfinite(k)
    distVal = 1e12;
    rmse = 1e6;
    resid = 1e6 * ones(height(calibOTM), 1);
    modelPrices = nan(height(calibOTM), 1);
    I0 = NaN;
    return;
end

fftOpts.optType = 'OTM';
[normOTM, I0] = additive_norm_call_fft(calibOTM.chi, eta, k, alpha, fftOpts);

scaleATM    = calibOTM.B0 .* calibOTM.sigmaATM .* sqrt(calibOTM.t);
modelPrices = scaleATM .* normOTM;
resid       = calibOTM.PRICE - modelPrices;
distVal     = sum(resid.^2);
rmse        = sqrt(distVal / numel(resid));
end
