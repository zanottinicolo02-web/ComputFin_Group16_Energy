function val = tempered_stable_psi(u, k, alpha)
% TEMPERED_STABLE_PSI Laplace exponent psi(u; k, alpha) of tempered stable G (Eq. 3).
%
%   val = tempered_stable_psi(u, k, alpha)
%
%   For 0 < alpha < 1:
%     psi(u; k, alpha) = (1/k) * ((1 - alpha)/alpha) * (1 - (1 + u*k/(1 - alpha))^alpha)
%   For alpha = 0:
%     psi(u; k, 0)     = -(1/k) * log(1 + u*k)
%   For k -> 0+:
%     psi(u; 0, alpha) = -u  (Bachelier limit)
%
%   Uses a 4-term Taylor expansion when |w| < 1e-5 to prevent cancellation
%   for small k or small |u|.

if nargin < 3 || isempty(alpha)
    alpha = 0.5;
end

if k == 0
    val = -u;
    return;
end

if alpha == 0
    w = u * k;
    val = zeros(size(w));
    small = abs(w) < 1e-5;
    if any(small(:))
        ws = w(small);
        val(small) = -u(small) .* (1 - ws/2 + (ws.^2)/3 - (ws.^3)/4 + (ws.^4)/5);
    end
    if any(~small(:))
        val(~small) = -(1 / k) * log(1 + w(~small));
    end
else
    w = u * (k / (1 - alpha));
    val = zeros(size(w));
    small = abs(w) < 1e-5;
    if any(small(:))
        ws = w(small);
        c1 = (1 - alpha) / 2;
        c2 = (1 - alpha) * (2 - alpha) / 6;
        c3 = (1 - alpha) * (2 - alpha) * (3 - alpha) / 24;
        c4 = (1 - alpha) * (2 - alpha) * (3 - alpha) * (4 - alpha) / 120;
        val(small) = -u(small) .* (1 - c1*ws + c2*(ws.^2) - c3*(ws.^3) + c4*(ws.^4));
    end
    if any(~small(:))
        val(~small) = ((1 - alpha) / (alpha * k)) * (1 - (1 + w(~small)).^alpha);
    end
end
end
