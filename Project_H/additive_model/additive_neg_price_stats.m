function res = additive_neg_price_stats(F0, B0, t, sigmaATM, eta, k, alpha)
% ADDITIVE_NEG_PRICE_STATS Compute negative-price probability P(F_T < 0)
%   and K=0 put price under Additive Bachelier, Bachelier (ATM vol), and Black (Point ix).
%
%   res = additive_neg_price_stats(F0, B0, t, sigmaATM, eta, k, alpha)
%
%   Computes:
%     - Additive Bachelier:
%         P(F_T < 0) = P(z < y0) = E[ Phi((y0 + eta*(G - 1)) / sqrt(G)) ]
%         Put(K=0)   = B0 * sigma_t * sqrt(t) * E[ c_b(-(y0 + eta*(G - 1)), sqrt(G)) ]
%       where y0 = -F0 / (sigma_t * sqrt(t)), sigma_t = sigmaATM / I0.
%     - Bachelier (ATM vol):
%         P(F_T < 0) = Phi(-F0 / (sigmaATM * sqrt(t)))
%         Put(K=0)   = B0 * sigmaATM * sqrt(t) * c_b(F0 / (sigmaATM * sqrt(t)), 1)
%     - Black model:
%         P(F_T < 0) = 0, Put(K=0) = 0.

if nargin < 7 || isempty(alpha)
    alpha = 0.5;
end

I0 = additive_atm_derivatives(eta, k, alpha);
sigma_t = sigmaATM / I0;
scale = sigma_t * sqrt(t);
y0 = -F0 / scale; % moneyness x = 0 - F0 = -F0

% Density of V = log(G)
if alpha == 0.5
    c0 = -0.5 * log(2 * pi * k);
    logPdfV = @(v) c0 - 0.5 * v - (2 / k) * (sinh(0.5 * v).^2);
    halfW = max(8.0, 2.2 * asinh(sqrt(35 * k)) + 4.0);
    vMin = -halfW;
    vMax =  halfW;
elseif alpha == 0
    invK = 1 / k;
    c0 = -invK * log(k) - gammaln(invK);
    logPdfV = @(v) c0 + invK * (v - exp(v));
    vMin = -max(12.0, 65 * k);
    vMax =  max(6.0, log(65 * k + 50));
else
    error('additive_neg_price_stats:UnsupportedAlpha', 'Supported alpha: 0.5 or 0.');
end

Phi = @(u) 0.5 * erfc(-u / sqrt(2));

% Exact real-space probability P(F_T < 0) = E[ Phi((y0 + eta*(G-1))/sqrt(G)) ]
fProb = @(v) Phi((y0 + eta * (exp(v) - 1)) .* exp(-0.5 * v)) .* exp(logPdfV(v));
probAdd = integral(fProb, vMin, vMax, 'AbsTol', 1e-13, 'RelTol', 1e-12);

% Exact K = 0 put price (real-space and FFT cross-check)
putAddReal = additive_call_realspace(-F0, t, sigma_t, eta, k, alpha, B0, 'P');
putAddFFT  = bachelier_lewis_fft(-F0, t, sigma_t, eta, k, alpha, B0, struct('optType', 'P'));

% Bachelier with ATM volatility
scaleBach = sigmaATM * sqrt(t);
probBach  = Phi(-F0 / scaleBach);
putBach   = bachelier_call(-F0, t, sigmaATM, B0, 'P');

res = struct( ...
    'F0', F0, ...
    'B0', B0, ...
    't', t, ...
    'sigmaATM', sigmaATM, ...
    'sigma_t', sigma_t, ...
    'prob_additive', probAdd, ...
    'put0_additive', putAddReal, ...
    'put0_additive_fft', putAddFFT, ...
    'prob_bachelier', probBach, ...
    'put0_bachelier', putBach, ...
    'prob_black', 0.0, ...
    'put0_black', 0.0 ...
);
end
