function [Ival, I0] = additive_implied_vol(arg, eta, k, alpha, mode, opts)
% ADDITIVE_IMPLIED_VOL Model implied volatility smile I(y) or I_hat(chi).
%
%   [Ival, I0] = additive_implied_vol(arg, eta, k, alpha, mode, opts)
%
%   Inputs:
%     arg   - Normalized moneyness:
%               mode = 'y'   (default): y = x / (sigma_t * sqrt(t)), returns I(y) (Eq. 13)
%               mode = 'chi'          : chi = x / (sigma_t^ATM * sqrt(t)), returns I_hat(chi) = I(I0*chi)/I0 (Eq. 19)
%     eta   - Skew parameter
%     k     - Vol-of-vol parameter >= 0
%     alpha - Hyperparameter (default 0.5)
%     mode  - 'y' (default) or 'chi'
%     opts  - Optional struct (e.g. opts.method = 'fft' (default) or 'realspace')
%
%   Outputs:
%     Ival  - Implied volatility smile values matching size(arg)
%     I0    - ATM level I0(eta, k)

if nargin < 4 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 5 || isempty(mode)
    mode = 'y';
end
if nargin < 6 || isempty(opts)
    opts = struct();
end

useRealSpace = isfield(opts, 'method') && strcmpi(opts.method, 'realspace');

if strcmpi(mode, 'chi')
    I0 = additive_atm_derivatives(eta, k, alpha);
    y = I0 * double(arg);
else
    if nargout >= 2
        I0 = additive_atm_derivatives(eta, k, alpha);
    end
    y = double(arg);
end

% Price OTM normalized options for best numerical stability in the wings
if useRealSpace
    otmPrice = additive_call_realspace(y, 1.0, 1.0, eta, k, alpha, 1.0, 'OTM');
else
    fftOpts = opts;
    fftOpts.optType = 'OTM';
    otmPrice = bachelier_lewis_fft(y, 1.0, 1.0, eta, k, alpha, 1.0, fftOpts);
end

optTypes = repmat("C", size(y));
optTypes(y < 0) = "P";
I_y = bachelier_implied_vol(otmPrice, y, 1.0, 1.0, optTypes);

if strcmpi(mode, 'chi')
    Ival = I_y / I0;
else
    Ival = I_y;
end
end
