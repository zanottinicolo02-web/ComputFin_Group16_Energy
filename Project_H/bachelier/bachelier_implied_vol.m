function iv = bachelier_implied_vol(price, x, t, B0, optType)
% BACHELIER_IMPLIED_VOL Compute normal (Bachelier) implied volatility.
%
%   iv = bachelier_implied_vol(price, x, t, B0, optType)
%
%   Inverts the Bachelier pricing formula (Eq. 5) using safeguarded
%   Newton-Raphson on the time value. Works for calls ('C'), puts ('P'),
%   or mixed arrays of option types.
%
%   Inputs:
%     price   - Option market/model price (scalar or array)
%     x       - Moneyness K - F0
%     t       - Time to maturity in years (> 0)
%     B0      - Discount factor (default 1)
%     optType - 'C' (default), 'P', or array of 'C'/'P'
%
%   Output:
%     iv      - Normal implied volatility (NaN if price violates no-arbitrage)

if nargin < 4 || isempty(B0)
    B0 = ones(size(price));
elseif isscalar(B0)
    B0 = repmat(B0, size(price));
end
if nargin < 5 || isempty(optType)
    isPut = false(size(price));
elseif ischar(optType) || (isstring(optType) && isscalar(optType))
    isPut = repmat(upper(char(optType)) == 'P', size(price));
else
    isPut = (upper(string(optType)) == "P");
end

if isscalar(t)
    t = repmat(t, size(price));
end
if isscalar(x)
    x = repmat(x, size(price));
end

iv = nan(size(price));
invSqrt2Pi = 1 / sqrt(2 * pi);

for idx = 1:numel(price)
    p  = double(price(idx));
    xi = double(x(idx));
    ti = double(t(idx));
    bi = double(B0(idx));

    if isnan(p) || isnan(xi) || ti <= 0 || bi <= 0
        continue;
    end

    % Convert to undiscounted time value: TV = V/B0 - intrinsic
    if isPut(idx)
        intrinsic = max(xi, 0);
    else
        intrinsic = max(-xi, 0);
    end
    tv = p / bi - intrinsic;

    if tv <= 0
        if tv >= -1e-12
            iv(idx) = 0;
        end
        continue;
    end

    sqrtT = sqrt(ti);
    m = abs(xi) / sqrtT;
    v = tv / sqrtT;

    % Exact ATM formula
    if m < 1e-14
        iv(idx) = sqrt(2 * pi) * v;
        continue;
    end

    % Exact lower bound: c_b(m, sig) < sig/sqrt(2*pi) => sig > sqrt(2*pi)*v
    lo = sqrt(2 * pi) * v;

    % Find strict upper bound where c_b(m, hi) >= v
    hi = max(lo * 1.5, m + sqrt(2 * pi) * v);
    while bachelier_norm_call(m, hi) < v
        lo = hi;
        hi = hi * 2;
        if hi > 1e8
            break;
        end
    end

    % Initial guess: rational/asymptotic approximation clamped in (lo, hi)
    if v / m < 1e-3
        % Deep OTM asymptotic guess: v ~ (sig^3 / (sqrt(2*pi) * m^2)) * exp(-m^2/(2*sig^2))
        s = m / sqrt(max(2 * log(m / (sqrt(2 * pi) * v)), 1.0));
    else
        s = sqrt(2 * pi) * v + 0.5 * m;
    end
    if ~(s > lo && s < hi)
        s = 0.5 * (lo + hi);
    end

    % Safeguarded Newton-Raphson (c_b is strictly increasing and convex in sigma)
    tol = 1e-13;
    for iter = 1:80
        fval = bachelier_norm_call(m, s) - v;
        if abs(fval) <= tol * max(1, v)
            break;
        end

        if fval < 0
            lo = s;
        else
            hi = s;
        end

        z = m / s;
        vega = invSqrt2Pi * exp(-0.5 * z^2);

        if vega > 1e-300
            sNew = s - fval / vega;
        else
            sNew = 0.5 * (lo + hi);
        end

        if ~(sNew > lo && sNew < hi)
            sNew = 0.5 * (lo + hi);
        end

        if abs(sNew - s) <= tol * max(1, s)
            s = sNew;
            break;
        end
        s = sNew;
    end

    iv(idx) = s;
end
end
