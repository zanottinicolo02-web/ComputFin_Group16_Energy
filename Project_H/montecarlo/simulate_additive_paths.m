function [fPaths, info] = simulate_additive_paths(timeGrid, expiryTimes, totalVarExp, eta, k, alpha, Nsim, opts)
% SIMULATE_ADDITIVE_PATHS Fast Monte Carlo path simulation of the additive process f
%   using the Lewis-FFT-S scheme (Azzone & Baviera 2023) (Point vii).
%
%   [fPaths, info] = simulate_additive_paths(timeGrid, expiryTimes, totalVarExp, eta, k, alpha, Nsim, opts)
%
%   For each interval (t_{j-1}, t_j] (with t_0 = 0):
%     1) Interpolate total variance V(t_j) = sigma_{t_j}^2 * t_j linearly between expiries.
%     2) Compute increment CDF P_j(x) of f_{t_j} - f_{t_{j-1}} with ONE FFT (lewis_cdf_fft).
%     3) Draw Nsim independent Uniform(0,1) random variables U and invert P_j(x) via
%        cubic spline interpolation (Lewis-FFT-S) with exponential tail extrapolation.
%     4) Accumulate f_{t_j} = f_{t_{j-1}} + df_j.
%
%   Inputs:
%     timeGrid    - Strictly increasing positive monitoring times t_1 < ... < t_n
%     expiryTimes - Calibrated option expiry times T_1 < ... < T_m
%     totalVarExp - Calibrated total variances sigma_{T_i}^2 * T_i at expiryTimes
%     eta, k      - Additive Bachelier parameters
%     alpha       - Hyperparameter in (0, 1) (default 0.5)
%     Nsim        - Number of Monte Carlo paths
%     opts        - Optional struct:
%                     M            : FFT grid exponent (default 14 -> N = 16384)
%                     interpMethod : 'spline' (default, Lewis-FFT-S) or 'linear'
%                     seed         : RNG seed (default 42; set [] to skip rng reset)
%                     antithetic   : logical (default false)
%
%   Outputs:
%     fPaths      - Nsim x n matrix of simulated f_{t_j} values
%     info        - Struct with per-step CDF diagnostics and timing

if nargin < 6 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 8 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'interpMethod') || isempty(opts.interpMethod)
    opts.interpMethod = 'spline';
end
if ~isfield(opts, 'antithetic') || isempty(opts.antithetic)
    opts.antithetic = false;
end
if ~isfield(opts, 'seed')
    opts.seed = 42;
end
if ~isempty(opts.seed)
    rng(opts.seed, 'twister');
end

timeGrid = timeGrid(:);
if any(timeGrid <= 0) || any(diff(timeGrid) <= 0)
    error('simulate_additive_paths:InvalidTimeGrid', ...
        'timeGrid must be strictly positive and strictly increasing.');
end

nSteps = numel(timeGrid);
VGrid = interp_total_variance(timeGrid, expiryTimes, totalVarExp);
VFull = [0; VGrid];

fPaths = zeros(Nsim, nSteps);
cdfList = cell(nSteps, 1);

tTotal = tic;
tCdfTotal = 0;
tSampleTotal = 0;

for j = 1:nSteps
    tCdf = tic;
    cdfJ = lewis_cdf_fft(VFull(j), VFull(j + 1), eta, k, alpha, opts);
    tCdfTotal = tCdfTotal + toc(tCdf);
    cdfList{j} = cdfJ;

    tSamp = tic;
    if opts.antithetic
        nHalf = floor(Nsim / 2);
        Uhalf = rand(nHalf, 1);
        if 2 * nHalf == Nsim
            U = [Uhalf; 1 - Uhalf];
        else
            U = [Uhalf; 1 - Uhalf; rand(1, 1)];
        end
    else
        U = rand(Nsim, 1);
    end

    df = invert_cdf(cdfJ, U, opts.interpMethod);
    tSampleTotal = tSampleTotal + toc(tSamp);

    if j == 1
        fPaths(:, j) = df;
    else
        fPaths(:, j) = fPaths(:, j - 1) + df;
    end
end

info = struct( ...
    'timeGrid', timeGrid, ...
    'VGrid', VGrid, ...
    'Nsim', Nsim, ...
    'interpMethod', opts.interpMethod, ...
    'antithetic', opts.antithetic, ...
    'totalTime', toc(tTotal), ...
    'cdfTime', tCdfTotal, ...
    'sampleTime', tSampleTotal, ...
    'cdfSteps', {cdfList} ...
);
end

function X = invert_cdf(cdfJ, U, method)
% Invert CDF on core [PLo, PHi] with spline (or linear) and exponential tails outside.
X = zeros(size(U));

inCore = (U >= cdfJ.PLo) & (U <= cdfJ.PHi);
inLeft = (U <  cdfJ.PLo);
inRight = (U > cdfJ.PHi);

if any(inCore)
    X(inCore) = interp1(cdfJ.PValid, cdfJ.xValid, U(inCore), method);
end
if any(inLeft)
    uL = max(U(inLeft), realmin);
    X(inLeft) = cdfJ.xMinValid + log(uL / cdfJ.PLo) / cdfJ.lambdaL;
end
if any(inRight)
    oneMinusU = max(1 - U(inRight), eps);
    X(inRight) = cdfJ.xMaxValid - log(oneMinusU / (1 - cdfJ.PHi)) / cdfJ.lambdaR;
end
end
