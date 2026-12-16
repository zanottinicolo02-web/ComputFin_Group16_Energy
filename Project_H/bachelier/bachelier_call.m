function price = bachelier_call(x, t, sigma, B0, optType)
% BACHELIER_CALL European call or put price under the Bachelier model (Eq. 5).
%
%   price = bachelier_call(x, t, sigma, B0, optType)
%
%   Inputs:
%     x       - Moneyness K - F0 (scalar or array)
%     t       - Time to maturity in years > 0
%     sigma   - Normal (Bachelier) volatility (> 0)
%     B0      - Discount factor (default 1)
%     optType - 'C' (default) or 'P' (char/string, or cellstr/string array)
%
%   Output:
%     price   - Option price

if nargin < 4 || isempty(B0)
    B0 = 1.0;
end
if nargin < 5 || isempty(optType)
    optType = 'C';
end

sqrtT = sqrt(t);
callPrice = B0 .* sqrtT .* bachelier_norm_call(x ./ sqrtT, sigma);

if ischar(optType) || (isstring(optType) && isscalar(optType))
    if upper(char(optType)) == 'P'
        price = callPrice + B0 .* x;
    else
        price = callPrice;
    end
else
    isPut = upper(string(optType)) == "P";
    price = callPrice + B0 .* x .* isPut;
end
end
