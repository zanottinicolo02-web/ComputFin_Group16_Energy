function [price, info] = bachelier_lewis_fft(x, t, sigma_t, eta, k, alpha, B0, opts)
% BACHELIER_LEWIS_FFT European call price via Bachelier-Lewis formula (Eq. 8)
%   evaluated with a SINGLE Fast Fourier Transform.
%
%   [price, info] = bachelier_lewis_fft(x, t, sigma_t, eta, k, alpha, B0, opts)
%
%   Evaluates:
%     C(x, t) = B0 * sigma_t * sqrt(t) * E[(z - y)+],   y = x / (sigma_t * sqrt(t))
%   using the shifted contour integral:
%     E[(z - y)+] = R_a + (exp(y*a)/(2*pi)) * int_{-inf}^{inf} phi^(z)(xi + i*a) / (i*xi - a)^2 * exp(-i*xi*y) dxi
%   for a in (-p+, p-) \ {0}, discretized on a uniform N-point grid and
%   computed with ONE fft call, followed by cubic spline interpolation.
%
%   Inputs:
%     x       - Moneyness K - F0 (scalar or array)
%     t       - Time to maturity > 0 (scalar)
%     sigma_t - Volatility parameter sigma_t > 0 (scalar)
%     eta     - Skew parameter
%     k       - Vol-of-vol parameter >= 0
%     alpha   - Tempered stable hyperparameter in [0, 1) (default 0.5)
%     B0      - Discount factor (default 1.0)
%     opts    - Optional struct with fields:
%                 M        : log2(N), default 13 (14 for alpha == 0)
%                 a        : manual contour shift in normalized z-space (optional)
%                 optType  : 'C' (default), 'P', or 'OTM' (C for x>=0, P for x<0)
%
%   Outputs:
%     price   - Option prices matching size(x)
%     info    - Struct with chosen shift a (normalized & unnormalized), N, dxi, dy, strip

if nargin < 6 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 7 || isempty(B0)
    B0 = 1.0;
end
if nargin < 8 || isempty(opts)
    opts = struct();
end

if isfield(opts, 'optType') && ~isempty(opts.optType)
    optType = opts.optType;
else
    optType = 'C';
end

scale = sigma_t * sqrt(t);
yQuery = double(x) / scale;
yFlat = yQuery(:);

% Handle exact Bachelier limit k == 0
if k == 0
    callNorm = bachelier_norm_call(yQuery, 1.0);
    price = format_option_output(callNorm, yQuery, scale, B0, optType);
    if nargout > 1
        info = struct('a_norm', NaN, 'a_x', NaN, 'N', 0, 'dxi', NaN, 'dy', NaN, ...
            'pPlus_z', inf, 'pMinus_z', inf);
    end
    return;
end

% Grid size N = 2^M
if isfield(opts, 'M') && ~isempty(opts.M)
    M = opts.M;
else
    if alpha == 0
        M = 14;
    else
        M = 13;
    end
end
N = 2^M;

% Analyticity strip of standardized variable z
[pPlus, pMinus] = additive_analyticity_strip(eta, k, alpha, 1.0);

% Choose optimal contour shift a in (-pPlus, pMinus) \ {0}
yMaxQ = max(1.0, max(abs(yFlat)));
if isfield(opts, 'a') && ~isempty(opts.a)
    a = opts.a;
else
    % Balance distance to nearest singularity (pole at 0 vs branch cut at -p+/p-)
    % while capping |a|*yMaxQ to avoid floating-point amplification in exp(y*a).
    aCap = min(1.0, 6.0 / yMaxQ);
    if pPlus >= pMinus
        a = -min(0.5 * pPlus, aCap);
    else
        a =  min(0.5 * pMinus, aCap);
    end
end

% Distance from shifted contour to nearest singularity
if a < 0
    dSing = min(-a, pPlus + a);
    Ra_func = @(y) zeros(size(y));
else
    dSing = min(a, pMinus - a);
    Ra_func = @(y) -y;
end

% Choose frequency spacing dxi balancing truncation error and discretization error
% Discretization error ~ exp(-2*pi*dSing/dxi) => want dxi <= 2*pi*dSing / 36
% Spatial domain half-width yMax = pi/dxi => want yMax >= yMaxQ + 6 => dxi <= pi/(yMaxQ + 6)
dxiHi = min(2 * pi * dSing / 36, pi / (yMaxQ + 6));

if alpha > 0
    % |phi^(z)(xi + ia)| ~ exp(-c * |xi|^(2*alpha)) with c = (1-alpha)/(alpha*k) * (k/(2*(1-alpha)))^alpha
    cDecay = ((1 - alpha) / (alpha * k)) * (k / (2 * (1 - alpha)))^alpha;
    xiTarget = (36 / max(cDecay, 1e-12))^(1 / (2 * alpha));
    xiTarget = min(max(xiTarget, 40), 2000);
else
    % Polynomial decay for alpha = 0: |phi/(i*xi-a)^2| ~ |xi|^(-2 - 2/k)
    xiTarget = min(max(120 * sqrt(max(k, 0.1)), 150), 2500);
end
dxiLo = 2 * xiTarget / N;

if dxiLo < dxiHi
    dxi = sqrt(dxiLo * dxiHi);
else
    % Increase N if needed so grid covers both range and spatial domain
    while dxiLo >= dxiHi && M < 17
        M = M + 1;
        N = 2^M;
        dxiLo = 2 * xiTarget / N;
    end
    dxi = sqrt(dxiLo * dxiHi);
end

dy = 2 * pi / (N * dxi);
xiMax = (N / 2) * dxi;
yMax  = (N / 2) * dy;

jIdx = (0:(N-1))';
xiGrid = -xiMax + jIdx * dxi;
yGrid  = -yMax  + jIdx * dy;

% Evaluate integrand g(xi) = phi^(z)(xi + i*a) / (i*xi - a)^2
u = xiGrid + 1i * a;
phiVal = additive_char_func(u, 1.0, 1.0, eta, k, alpha);
g = phiVal ./ ((1i * xiGrid - a).^2);

% Single FFT with exact centered phase factors (-1)^j and (-1)^m (since N/2 is even)
alt = ones(N, 1);
alt(2:2:end) = -1;
integralGrid = real((dxi / (2 * pi)) * (alt .* fft(alt .* g)));

% Restrict to local window around query points before spline interpolation
% so exp(y*a) never amplifies far-tail roundoff noise
pad = max(12 * dy, 1.0);
yLo = min(yFlat) - pad;
yHi = max(yFlat) + pad;
mask = (yGrid >= yLo) & (yGrid <= yHi);

ySub = yGrid(mask);
cSub = Ra_func(ySub) + exp(ySub * a) .* integralGrid(mask);

callNormFlat = interp1(ySub, cSub, yFlat, 'spline');
callNorm = reshape(callNormFlat, size(yQuery));

% Enforce no-arbitrage lower bound max(-y, 0) against tiny numerical undershoot
callNorm = max(callNorm, max(-yQuery, 0));

price = format_option_output(callNorm, yQuery, scale, B0, optType);

if nargout > 1
    info = struct( ...
        'a_norm', a, ...
        'a_x', a / scale, ...
        'N', N, ...
        'M', M, ...
        'dxi', dxi, ...
        'dy', dy, ...
        'xiMax', xiMax, ...
        'yMax', yMax, ...
        'pPlus_z', pPlus, ...
        'pMinus_z', pMinus, ...
        'pPlus_t', pPlus / scale, ...
        'pMinus_t', pMinus / scale ...
    );
end
end

function price = format_option_output(callNorm, yQuery, scale, B0, optType)
callPrice = B0 .* scale .* callNorm;
if ischar(optType) || (isstring(optType) && isscalar(optType))
    ot = upper(char(optType));
    if strcmp(ot, 'P')
        price = callPrice + B0 .* scale .* yQuery;
    elseif strcmp(ot, 'OTM')
        price = callPrice + B0 .* scale .* yQuery .* (yQuery < 0);
    else
        price = callPrice;
    end
else
    isPut = upper(string(optType)) == "P";
    price = callPrice + B0 .* scale .* yQuery .* isPut;
end
end
