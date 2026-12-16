function [price, stdA, varA] = bachelier_asian_call(K, F0, B0, monitorTimes, expiryTimes, atmVols)
% BACHELIER_ASIAN_CALL Closed-form arithmetic average price call under
%   the Bachelier model with time-dependent ATM volatility (Point viii).
%
%   [price, stdA, varA] = bachelier_asian_call(K, F0, B0, monitorTimes, expiryTimes, atmVols)
%
%   In the time-dependent Bachelier model, F_s = F_0 + int_0^s sigma_inst(u) dW_u
%   with total variance V_b(s) = Var(F_s) = (sigma_s^ATM)^2 * s interpolated
%   linearly between option expiries (with V_b(0) = 0).
%   Since increments are independent Gaussian, the arithmetic average
%     A = (1/n) * sum_{j=1}^n F_{t_j}
%   is Gaussian with E[A] = F_0 and
%     Var(A) = (1/n^2) * sum_{j=1}^n (2*(n - j) + 1) * V_b(t_j).
%
%   Inputs:
%     K            - Vector of strikes
%     F0           - Initial forward price (or effective forward F0_bar)
%     B0           - Discount factor to payment date
%     monitorTimes - Sorted vector of monitoring times t_1 < ... < t_n (ACT/365)
%     expiryTimes  - Calibrated option expiry times T_1 < ... < T_m
%     atmVols      - Market ATM normal volatilities at expiryTimes
%
%   Outputs:
%     price        - Exact Bachelier average price call values for strikes K
%     stdA         - Standard deviation of A
%     varA         - Variance of A

monitorTimes = sort(monitorTimes(:));
n = numel(monitorTimes);

% Piecewise linear interpolation of total variance V_b(s) = (sigma_s^ATM)^2 * s
V_exp = (atmVols(:).^2) .* expiryTimes(:);
V_mon = interp_total_variance(monitorTimes, expiryTimes, V_exp);

% Exact variance of arithmetic average
weights = (2 * (n - (1:n)') + 1);
varA = sum(weights .* V_mon) / (n^2);
stdA = sqrt(varA);

% Closed-form Bachelier call price: B0 * c_b(K - F0, stdA)
price = B0 .* bachelier_norm_call(K - F0, stdA);
end
