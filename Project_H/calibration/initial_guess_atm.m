function res = initial_guess_atm(allOTM, alpha, chiMax)
% INITIAL_GUESS_ATM Initial guess for (eta, k) from ATM expansion (Point v, Prop. 2.8).
%
%   res = initial_guess_atm(allOTM, alpha, chiMax)
%
%   From Proposition 2.8 and I_hat(chi) = I(I0*chi) / I0:
%     I_hat(chi) = 1 + I0' * chi + (1/2) * (I0 * I0'') * chi^2 + o(chi^2)
%   Estimates skew s1 = I0' and curvature s2 = I0 * I0'' on |chi| <= chiMax
%   (default 0.75) by quadratic OLS (constrained at I_hat(0) = 1, plus
%   unconstrained for diagnostics), then solves the 2x2 nonlinear system
%     [ I0'(eta, k) - s1 ; I0(eta, k)*I0''(eta, k) - s2 ] = [0 ; 0]
%   for (eta, k) via damped Gauss-Newton in (eta, ln k).

if nargin < 2 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 3 || isempty(chiMax)
    chiMax = 0.75;
end

idx = abs(allOTM.chi) <= chiMax;
chi  = allOTM.chi(idx);
Ihat = allOTM.Ihat(idx);

% Constrained quadratic regression forcing I_hat(0) = 1:
%   I_hat(chi) - 1 = s1 * chi + 0.5 * s2 * chi^2
Xcon = [chi(:), 0.5 * (chi(:).^2)];
bCon = Xcon \ (Ihat(:) - 1.0);
s1 = bCon(1);
s2 = bCon(2);
yhatCon = 1.0 + Xcon * bCon;
R2Con = 1 - sum((Ihat(:) - yhatCon).^2) / sum((Ihat(:) - mean(Ihat(:))).^2);

% Unconstrained quadratic regression for comparison:
%   I_hat(chi) = c0 + s1_u * chi + 0.5 * s2_u * chi^2
Xunc = [ones(numel(chi), 1), chi(:), 0.5 * (chi(:).^2)];
bUnc = Xunc \ Ihat(:);
c0Unc = bUnc(1);
s1Unc = bUnc(2);
s2Unc = bUnc(3);
yhatUnc = Xunc * bUnc;
R2Unc = 1 - sum((Ihat(:) - yhatUnc).^2) / sum((Ihat(:) - mean(Ihat(:))).^2);

% Solve [I0'(eta, k) - s1; I0(eta, k)*I0''(eta, k) - s2] = 0
[etaCon, kCon, resNormCon] = solve_atm_system(s1, s2, alpha);
[etaUnc, kUnc, resNormUnc] = solve_atm_system(s1Unc, s2Unc, alpha);

[I0c, I0pc, I0ppc] = additive_atm_derivatives(etaCon, kCon, alpha);

res = struct( ...
    'chiMax', chiMax, ...
    'nPoints', sum(idx), ...
    'skew', s1, ...
    'curvature', s2, ...
    'R2', R2Con, ...
    'eta', etaCon, ...
    'k', kCon, ...
    'I0', I0c, ...
    'I0p_check', I0pc, ...
    'I0I0pp_check', I0c * I0ppc, ...
    'residualNorm', resNormCon, ...
    'unconstrained', struct( ...
        'c0', c0Unc, 'skew', s1Unc, 'curvature', s2Unc, 'R2', R2Unc, ...
        'eta', etaUnc, 'k', kUnc, 'residualNorm', resNormUnc ...
    ) ...
);
end

function [etaStar, kStar, resNorm] = solve_atm_system(s1Target, s2Target, alpha)
% Pure-MATLAB damped Newton / Levenberg-Marquardt solver in theta = [eta; log(k)]
resFun = @(th) atm_residual(th, s1Target, s2Target, alpha);

% Reasonable starting point: for small k, I0' ~ -eta*k/sqrt(2*pi) approx, I0'' ~ k/2
theta = [-sign(s1Target) * 0.5; log(max(0.5, 2 * abs(s2Target)))];
lambda = 1e-4;
r = resFun(theta);
cost = 0.5 * (r' * r);

for iter = 1:60
    if norm(r) < 1e-12
        break;
    end
    % Central finite-difference Jacobian
    h = 1e-6;
    J = zeros(2, 2);
    for j = 1:2
        e = zeros(2, 1); e(j) = h;
        J(:, j) = (resFun(theta + e) - resFun(theta - e)) / (2 * h);
    end

    % Levenberg-Marquardt step
    A = J' * J + lambda * eye(2);
    g = J' * r;
    step = -A \ g;

    % Limit step size in log(k) and eta to stay in numerically well-behaved domain
    step(1) = max(min(step(1), 2.0), -2.0);
    step(2) = max(min(step(2), 1.5), -1.5);

    thetaNew = theta + step;
    thetaNew(2) = max(min(thetaNew(2), log(50)), log(1e-5));
    rNew = resFun(thetaNew);
    costNew = 0.5 * (rNew' * rNew);

    if costNew < cost
        theta = thetaNew;
        r = rNew;
        cost = costNew;
        lambda = max(lambda * 0.3, 1e-12);
    else
        lambda = min(lambda * 5.0, 1e6);
    end
end

% Fallback polish with fminsearch if needed
if norm(r) > 1e-8
    obj = @(th) sum(resFun(th).^2);
    theta = fminsearch(obj, theta, optimset('TolX', 1e-11, 'TolFun', 1e-14, 'MaxFunEvals', 1000));
    r = resFun(theta);
end

etaStar = theta(1);
kStar   = exp(theta(2));
resNorm = norm(r);
end

function r = atm_residual(theta, s1Target, s2Target, alpha)
eta = theta(1);
k   = exp(theta(2));
[I0, I0p, I0pp] = additive_atm_derivatives(eta, k, alpha);
r = [I0p - s1Target; I0 * I0pp - s2Target];
end
