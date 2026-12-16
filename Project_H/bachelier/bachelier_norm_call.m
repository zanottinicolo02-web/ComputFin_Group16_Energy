function c = bachelier_norm_call(y, sigma)
% BACHELIER_NORM_CALL Normalized Bachelier call price c_b(y, sigma) (Eq. 6).
%
%   c = bachelier_norm_call(y, sigma)
%
%   Computes c_b(y, sigma) = -y * Phi(-y/sigma) + sigma * phi(-y/sigma)
%   in a numerically stable way using erfcx to avoid cancellation in the wings.
%
%   Inputs:
%     y     - Normalized moneyness (scalar or array)
%     sigma - Normalized volatility > 0 (scalar or compatible array)
%
%   Output:
%     c     - Normalized call price c_b(y, sigma)

% Ensure compatible shapes via implicit expansion
y = double(y);
sigma = double(sigma);

% Use symmetry: c_b(y, sigma) = max(-y, 0) + TV(|y|, sigma)
% where TV(m, sigma) = c_b(m, sigma) for m = |y| >= 0.
m = abs(y);
z = m ./ sigma; % z >= 0

% Compute TV(m, sigma) = sigma * exp(-z^2/2) * (1/sqrt(2*pi) - (z/2)*erfcx(z/sqrt(2)))
invSqrt2Pi = 1 / sqrt(2 * pi);
invSqrt2   = 1 / sqrt(2);

tv = zeros(size(z));
smallZ = (z <= 25);
if any(smallZ(:))
    zs = z(smallZ);
    if isscalar(sigma)
        sigS = sigma;
    else
        sigS = sigma(smallZ);
    end
    tv(smallZ) = sigS .* exp(-0.5 * zs.^2) .* (invSqrt2Pi - 0.5 * zs .* erfcx(zs * invSqrt2));
end
if any(~smallZ(:))
    % Asymptotic expansion for large z: 1/sqrt(2*pi) - (z/2)*erfcx(z/sqrt(2)) ~ (1/sqrt(2*pi)) * (1/z^2 - 3/z^4 + 15/z^6)
    zl = z(~smallZ);
    if isscalar(sigma)
        sigL = sigma;
    else
        sigL = sigma(~smallZ);
    end
    invZ2 = 1 ./ (zl.^2);
    tv(~smallZ) = sigL .* exp(-0.5 * zl.^2) .* invSqrt2Pi .* invZ2 .* (1 - 3 * invZ2 + 15 * invZ2.^2);
end

tv = max(tv, 0);
c = max(-y, 0) + tv;
end
