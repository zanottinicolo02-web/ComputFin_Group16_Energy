function res = calibrate_cascade(calibOTM, eta0, k0, alpha, opts)
% CALIBRATE_CASCADE Cascade calibration Step 3: optimize (eta, k) minimizing Eq. (20).
%
%   res = calibrate_cascade(calibOTM, eta0, k0, alpha, opts)
%
%   Optimizes over unconstrained theta = [eta, ln(k)] so k > 0 is enforced.
%   Uses lsqnonlin (Optimization Toolbox) if available, else fminsearch (base MATLAB),
%   unless overridden via opts.solver ('auto', 'lsqnonlin', 'fminunc', 'fminsearch').
%
%   Outputs a struct with:
%     eta0, k0, rmseInit, distInit, eta, k, I0, rmseFinal, distFinal,
%     nFevals, elapsedTime, solver, modelPrices, resid, rmsePerExpiry

if nargin < 4 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 5 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'solver') || isempty(opts.solver)
    opts.solver = 'auto';
end
if ~isfield(opts, 'fftOpts') || isempty(opts.fftOpts)
    opts.fftOpts = struct();
end

% Initial evaluation
[distInit, rmseInit] = calibration_objective(eta0, k0, calibOTM, alpha, opts.fftOpts);

% Choose solver
solver = lower(opts.solver);
if strcmp(solver, 'auto')
    if exist('lsqnonlin', 'file') == 2
        solver = 'lsqnonlin';
    else
        solver = 'fminsearch';
    end
end

nFevals = 0;
theta0 = [double(eta0), log(double(k0))];
lb = [-25, log(1e-4)];
ub = [ 25, log(50)];

tStart = tic;
switch solver
    case 'lsqnonlin'
        lsqOpts = optimoptions('lsqnonlin', ...
            'Display', 'off', ...
            'FunctionTolerance', 1e-10, ...
            'StepTolerance', 1e-8, ...
            'OptimalityTolerance', 1e-8, ...
            'MaxFunctionEvaluations', 500);
        thetaStar = lsqnonlin(@residWrapper, theta0, lb, ub, lsqOpts);

    case 'fminunc'
        uncOpts = optimoptions('fminunc', ...
            'Display', 'off', ...
            'Algorithm', 'quasi-newton', ...
            'OptimalityTolerance', 1e-8, ...
            'StepTolerance', 1e-8, ...
            'MaxFunctionEvaluations', 500);
        thetaStar = fminunc(@distWrapper, theta0, uncOpts);

    case 'fminsearch'
        nmOpts = optimset( ...
            'Display', 'off', ...
            'TolX', 1e-7, ...
            'TolFun', 1e-10, ...
            'MaxFunEvals', 600, ...
            'MaxIter', 400);
        thetaStar = fminsearch(@distWrapper, theta0, nmOpts);

    otherwise
        error('calibrate_cascade:UnknownSolver', 'Unknown solver: %s', solver);
end
elapsed = toc(tStart);

etaStar = thetaStar(1);
kStar   = exp(thetaStar(2));
[distFinal, rmseFinal, resid, modelPrices, I0] = ...
    calibration_objective(etaStar, kStar, calibOTM, alpha, opts.fftOpts);

% Compute RMSE per expiry
codes = unique(calibOTM.CODE, 'stable');
nExp  = numel(codes);
expRMSE = zeros(nExp, 1);
expT    = zeros(nExp, 1);
expN    = zeros(nExp, 1);
for i = 1:nExp
    m = (calibOTM.CODE == codes(i));
    expRMSE(i) = sqrt(mean(resid(m).^2));
    expT(i)    = calibOTM.t(find(m, 1));
    expN(i)    = sum(m);
end
rmsePerExpiry = table(codes, expT, expN, expRMSE, ...
    'VariableNames', {'CODE','t','nOTM','RMSE'});

res = struct( ...
    'eta0', eta0, ...
    'k0', k0, ...
    'distInit', distInit, ...
    'rmseInit', rmseInit, ...
    'eta', etaStar, ...
    'k', kStar, ...
    'I0', I0, ...
    'distFinal', distFinal, ...
    'rmseFinal', rmseFinal, ...
    'nFevals', nFevals, ...
    'elapsedTime', elapsed, ...
    'solver', solver, ...
    'modelPrices', modelPrices, ...
    'resid', resid, ...
    'rmsePerExpiry', rmsePerExpiry ...
);

    function r = residWrapper(th)
        nFevals = nFevals + 1;
        [~, ~, r] = calibration_objective(th(1), exp(th(2)), calibOTM, alpha, opts.fftOpts);
    end

    function d = distWrapper(th)
        nFevals = nFevals + 1;
        if th(1) < lb(1) || th(1) > ub(1) || th(2) < lb(2) || th(2) > ub(2)
            d = 1e12;
            return;
        end
        d = calibration_objective(th(1), exp(th(2)), calibOTM, alpha, opts.fftOpts);
    end
end
