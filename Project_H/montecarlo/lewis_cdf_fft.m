function cdfStruct = lewis_cdf_fft(V1, V2, eta, k, alpha, opts)
% LEWIS_CDF_FFT Increment CDF P(x) = P(f_{t2} - f_{t1} <= x) via ONE FFT
%   following Azzone & Baviera (2023) "A fast Monte Carlo scheme for additive
%   processes and option pricing".
%
%   cdfStruct = lewis_cdf_fft(V1, V2, eta, k, alpha, opts)
%
%   Given total variances V1 = sigma_{t1}^2 * t1 and V2 = sigma_{t2}^2 * t2
%   (with 0 <= V1 < V2), the increment characteristic function is:
%     phi_{t1,t2}(u) = phi_{t2}(u) / phi_{t1}(u)
%   analytic in Im(u) in (-p^+_{t2}, p^-_{t2}).
%   Uses the shifted Lewis CDF formula (Azzone & Baviera 2023, Eq. 2-3):
%     P(x) = R_a - (exp(-a*x)/pi) * int_0^inf Re[ exp(-i*u*x) * phi_{t1,t2}(u - i*a) / (i*u + a) ] du
%   with optimal shift a and optimal frequency step h(N) from Proposition 2.2.
%
%   Inputs:
%     V1, V2 - Total variances at start and end of increment (0 <= V1 < V2)
%     eta, k - Additive Bachelier parameters (k > 0)
%     alpha  - Hyperparameter in (0, 1) (default 0.5; note alpha = 0 has an atom!)
%     opts   - Optional struct:
%                M       : log2(N), default 14 (N = 16384)
%                pTol    : tail truncation threshold for monotone CDF grid (default 1e-10)
%
%   Output:
%     cdfStruct - Struct with fields xValid, PValid, tailLeft, tailRight,
%                 a, h, gamma, N, M, pPlus_t2, pMinus_t2

if nargin < 5 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 6 || isempty(opts)
    opts = struct();
end
if alpha <= 0 || alpha >= 1
    error('lewis_cdf_fft:InvalidAlpha', ...
        'Lewis-FFT-S requires exponential CF decay (0 < alpha < 1). For alpha=0, increment CF does not vanish as |u|->inf.');
end
if V2 <= V1 || V1 < 0
    error('lewis_cdf_fft:InvalidVariance', ...
        'Require 0 <= V1 < V2 (got V1=%.6g, V2=%.6g).', V1, V2);
end

if isfield(opts, 'M') && ~isempty(opts.M)
    M = opts.M;
else
    M = 14; % N = 16384
end
if isfield(opts, 'pTol') && ~isempty(opts.pTol)
    pTol = opts.pTol;
else
    pTol = 1e-10;
end

scale1 = sqrt(V1);
scale2 = sqrt(V2);

% Analyticity strip of increment CF is determined by t2 (Theorem 2.1 of Azzone & Baviera 2023)
[pPlus_t2, pMinus_t2] = additive_analyticity_strip(eta, k, alpha, scale2);

% Optimal contour shift a (Proposition 2.2): maximize min distance to strip edge
if pPlus_t2 >= pMinus_t2
    a =  0.5 * pPlus_t2;
    Ra = 1.0;
    pMax = pPlus_t2;
else
    a = -0.5 * pMinus_t2;
    Ra = 0.0;
    pMax = pMinus_t2;
end

% Asymptotic decay |phi_{t1,t2}(u - ia)| ~ exp(-b * |u|^omega)
omega = 2 * alpha; % omega = 1 for alpha = 1/2
cAlpha = ((1 - alpha) / (alpha * k)) * (k / (2 * (1 - alpha)))^alpha;
b = cAlpha * (V2^alpha - V1^alpha);

% Compute FFT CDF; increase M automatically if tail coverage is insufficient
maxM = max(M + 3, 17);
while true
    N = 2^M;
    % Optimal frequency step balancing discretization and range error (Section 2.2)
    h = (pi * pMax / (b * (N^omega)))^(1 / (omega + 1));
    gamma = 2 * pi / (N * h);
    xMin = -(N / 2) * gamma; % = -pi / h

    lIdx = (0:(N-1))';
    uGrid = (lIdx + 0.5) * h;
    xGrid = xMin + lIdx * gamma;

    % Increment characteristic function phi_{t1,t2}(u - i*a) = phi_{t2}(u - i*a) / phi_{t1}(u - i*a)
    zArg = uGrid - 1i * a;
    [~, logPhi2] = additive_char_func(zArg, scale2, 1.0, eta, k, alpha);
    if V1 > 0
        [~, logPhi1] = additive_char_func(zArg, scale1, 1.0, eta, k, alpha);
        phiInc = exp(logPhi2 - logPhi1);
    else
        phiInc = exp(logPhi2);
    end

    g = phiInc ./ (1i * uGrid + a);

    % Single FFT: sum_{l=0}^{N-1} exp(-i*(l+1/2)*h*x_m) * g_l = i * exp(-i*pi*m/N) * fft((-1)^l * g_l)
    alt = ones(N, 1);
    alt(2:2:end) = -1;
    fftOut = fft(alt .* g);
    phaseM = 1i * exp(-1i * (pi / N) * lIdx);
    PGrid = Ra - (exp(-a * xGrid) / pi) .* h .* real(phaseM .* fftOut);

    % Extract strictly increasing central region around x = 0 (E[df] = 0)
    [~, iZero] = min(abs(xGrid));
    % Refine anchor to point closest to P = 0.5 within +/- 5*std of increment
    incStd = sqrt((1 + k * eta^2) * (V2 - V1));
    winMask = abs(xGrid) <= max(5 * incStd, 20 * gamma);
    winIdx = find(winMask);
    [~, relMid] = min(abs(PGrid(winIdx) - 0.5));
    iMid = winIdx(relMid);

    % Walk left while strictly decreasing and above pTol
    iLeft = iMid;
    while iLeft > 1 && PGrid(iLeft - 1) < PGrid(iLeft) && PGrid(iLeft - 1) > pTol
        iLeft = iLeft - 1;
    end
    % Walk right while strictly increasing and below 1 - pTol
    iRight = iMid;
    while iRight < N && PGrid(iRight + 1) > PGrid(iRight) && PGrid(iRight + 1) < (1 - pTol)
        iRight = iRight + 1;
    end

    xValid = xGrid(iLeft:iRight);
    PValid = PGrid(iLeft:iRight);

    % Ensure at least [1e-7, 1 - 1e-7] coverage and enough points for cubic spline
    if numel(xValid) >= 20 && PValid(1) <= 1e-7 && PValid(end) >= (1 - 1e-7)
        break;
    end
    if M >= maxM
        break;
    end
    M = M + 1;
end

% Exponential tail extrapolation parameters for ultra-rare U outside [PValid(1), PValid(end)]
% Left tail:  P(x) ~ P_lo * exp(lambdaL * (x - x_lo)), lambdaL > 0
% Right tail: 1 - P(x) ~ (1 - P_hi) * exp(-lambdaR * (x - x_hi)), lambdaR > 0
dLogPL = (log(PValid(2)) - log(PValid(1))) / (xValid(2) - xValid(1));
lambdaL = max(dLogPL, pMinus_t2 * 0.5);
if ~isfinite(lambdaL) || lambdaL <= 0
    lambdaL = pMinus_t2;
end

dLogPR = -(log(1 - PValid(end)) - log(1 - PValid(end - 1))) / (xValid(end) - xValid(end - 1));
lambdaR = max(dLogPR, pPlus_t2 * 0.5);
if ~isfinite(lambdaR) || lambdaR <= 0
    lambdaR = pPlus_t2;
end

cdfStruct = struct( ...
    'xValid', xValid, ...
    'PValid', PValid, ...
    'xMinValid', xValid(1), ...
    'xMaxValid', xValid(end), ...
    'PLo', PValid(1), ...
    'PHi', PValid(end), ...
    'lambdaL', lambdaL, ...
    'lambdaR', lambdaR, ...
    'a', a, ...
    'h', h, ...
    'gamma', gamma, ...
    'N', N, ...
    'M', M, ...
    'pPlus_t2', pPlus_t2, ...
    'pMinus_t2', pMinus_t2, ...
    'V1', V1, ...
    'V2', V2 ...
);
end
