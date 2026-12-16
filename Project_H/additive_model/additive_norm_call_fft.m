function [calC, I0, info] = additive_norm_call_fft(chi, eta, k, alpha, opts)
% ADDITIVE_NORM_CALL_FFT Normalized call price C(chi; eta, k) (Prop. 3.1, Eq. 19)
%   computed with ONE FFT across all normalized moneynesses chi.
%
%   [calC, I0, info] = additive_norm_call_fft(chi, eta, k, alpha, opts)
%
%   Computes:
%     C(chi; eta, k) = (1/I0) * E[ c_b(I0*chi + eta*(G - 1), sqrt(G)) ]
%                    = (1/I0) * E[ (z - I0*chi)+ ]
%   Because this quantity is maturity-independent, all options across all
%   expiries are priced simultaneously with a single FFT call.
%
%   Inputs:
%     chi   - Normalized moneyness x / (sigma_t^ATM * sqrt(t))
%     eta   - Skew parameter
%     k     - Vol-of-vol parameter >= 0
%     alpha - Hyperparameter in [0, 1) (default 0.5)
%     opts  - Optional struct forwarded to bachelier_lewis_fft (e.g. opts.optType = 'OTM')
%
%   Outputs:
%     calC  - Normalized call (or put/OTM) price matching size(chi)
%     I0    - ATM factor I0(eta, k)
%     info  - FFT diagnostics struct

if nargin < 4 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 5 || isempty(opts)
    opts = struct();
end

I0 = additive_atm_derivatives(eta, k, alpha);
y = I0 * double(chi);

% E[(z - y)+] via Bachelier-Lewis FFT with sigma_t = 1, t = 1, B0 = 1
if nargout >= 3
    [valZ, info] = bachelier_lewis_fft(y, 1.0, 1.0, eta, k, alpha, 1.0, opts);
else
    valZ = bachelier_lewis_fft(y, 1.0, 1.0, eta, k, alpha, 1.0, opts);
end

calC = valZ / I0;
end
