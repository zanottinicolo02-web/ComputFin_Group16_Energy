function V = interp_total_variance(s, expiryTimes, totalVarExp)
% INTERP_TOTAL_VARIANCE Piecewise linear interpolation of total variance V(s) = sigma_s^2 * s.
%
%   V = interp_total_variance(s, expiryTimes, totalVarExp)
%
%   Anchors V(0) = 0 and linearly interpolates between the option expiries
%   (0 < T_1 < ... < T_m). Checks that totalVarExp is strictly increasing
%   so the resulting additive process satisfies Lemma A.1.

tNodes = [0; expiryTimes(:)];
vNodes = [0; totalVarExp(:)];

if any(diff(tNodes) <= 0)
    error('interp_total_variance:NonIncreasingTime', ...
        'expiryTimes must be strictly positive and strictly increasing.');
end
if any(diff(vNodes) <= 0)
    error('interp_total_variance:NonIncreasingVariance', ...
        'Total variance sigma_t^2 * t must be strictly increasing in t (Lemma A.1).');
end

V = interp1(tNodes, vNodes, s, 'linear', 'extrap');
if any(V(:) < 0)
    error('interp_total_variance:NegativeVariance', ...
        'Interpolated total variance must be non-negative.');
end
end
