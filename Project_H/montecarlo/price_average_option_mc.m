function tbl = price_average_option_mc(fPaths, F0_avg, F0_end, B0, K, euroExact, alphaCI)
% PRICE_AVERAGE_OPTION_MC Price arithmetic average price call by Monte Carlo
%   using the European call at expiry as a control variate (Points viii & xi).
%
%   tbl = price_average_option_mc(fPaths, F0_avg, F0_end, B0, K, euroExact, alphaCI)
%
%   Computes for each strike K(i):
%     A     = F0_avg + mean(fPaths, 2)
%     F_end = F0_end + fPaths(:, end)
%     Y     = B0 * max(A - K(i), 0)           (average price call payoff)
%     Z     = B0 * max(F_end - K_euro(i), 0)  (control variate: European call)
%   where K_euro = K - (F0_avg - F0_end) so that the moneyness K - F0_avg
%   of the Asian call matches the moneyness of the European call control variate
%   (for a single futures contract, F0_avg == F0_end and K_euro == K).
%
%   Inputs:
%     fPaths    - Nsim x n simulated process paths on monitoring dates
%     F0_avg    - Initial average forward level (F0 for Point viii; rolled F0_bar for Point xi)
%     F0_end    - Initial forward level of European control variate (usually equal to F0_avg)
%     B0        - Discount factor to payment date
%     K         - Vector of strikes
%     euroExact - Exact European call prices at payment date for moneyness K - F0_avg
%     alphaCI   - Confidence level significance (default 0.05 -> 95% CI)
%
%   Output:
%     tbl       - Summary table with crude MC, CV MC, standard errors, 95% CIs,
%                 optimal beta, correlation rho, and variance reduction factor (VRF)

if nargin < 7 || isempty(alphaCI)
    alphaCI = 0.05;
end

K = K(:);
euroExact = euroExact(:);
nK = numel(K);
Nsim = size(fPaths, 1);

% Normal critical value z_{1 - alpha/2} without Statistics Toolbox
zCrit = sqrt(2) * erfcinv(alphaCI);

A    = F0_avg + mean(fPaths, 2);
fEnd = fPaths(:, end);

priceCrude = zeros(nK, 1);
seCrude    = zeros(nK, 1);
priceCV    = zeros(nK, 1);
seCV       = zeros(nK, 1);
ciLoCV     = zeros(nK, 1);
ciHiCV     = zeros(nK, 1);
cOpt       = zeros(nK, 1);
rhoYZ      = zeros(nK, 1);
vrf        = zeros(nK, 1);

for i = 1:nK
    xK = K(i) - F0_avg;
    Y = B0 * max(A - K(i), 0);
    Z = B0 * max((F0_end + fEnd) - (F0_end + xK), 0); % = B0 * max(fEnd - xK, 0)

    meanY = mean(Y);
    varY  = var(Y);
    priceCrude(i) = meanY;
    seCrude(i)    = sqrt(varY / Nsim);

    meanZ = mean(Z);
    varZ  = var(Z);
    if varZ > 0
        covYZ = mean((Y - meanY) .* (Z - meanZ)) * (Nsim / (Nsim - 1));
        cHat  = covYZ / varZ;
        rho   = covYZ / sqrt(max(varY * varZ, realmin));
    else
        cHat = 0;
        rho  = 0;
    end

    Ycv = Y - cHat * (Z - euroExact(i));
    priceCV(i) = mean(Ycv);
    varCV      = var(Ycv);
    seCV(i)    = sqrt(varCV / Nsim);
    ciLoCV(i)  = priceCV(i) - zCrit * seCV(i);
    ciHiCV(i)  = priceCV(i) + zCrit * seCV(i);
    cOpt(i)    = cHat;
    rhoYZ(i)   = rho;
    vrf(i)     = varY / max(varCV, realmin);
end

tbl = table( ...
    K, K - F0_avg, priceCrude, seCrude, priceCV, seCV, ciLoCV, ciHiCV, ...
    cOpt, rhoYZ, vrf, ...
    'VariableNames', {'Strike','Moneyness','MC_Crude','SE_Crude', ...
                      'MC_CV','SE_CV','CI95_Lo','CI95_Hi', ...
                      'CV_Beta','Corr_YZ','VRF'} ...
);
end
