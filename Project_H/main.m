%% ========================================================================
%  Project 8: Additive Bachelier Model — Cascade Calibration & Average
%             Price Options (WTI Crude Oil)
%  Reference: Baviera & Massaria (2026), J. Comput. Appl. Math. 487:117741
%  ========================================================================
%  Each section below corresponds to one point (i - xii) of Project_8.pdf.
%  Figures are displayed interactively and saved to ./figures/.

clear; close all; clc;
startup_project();

% Use light figure theme by default for clean readable plots (MATLAB R2025a+)
try
    set(groot, 'defaultFigureTheme', 'light');
catch
end

% Global project parameters
alpha     = 0.5;                       % Normal Inverse Gaussian (NIG) case
valueDate = datetime(2020, 4, 29);     % Valuation date: 29 April 2020
effr      = 0.0005;                    % Effective Fed Funds Rate (~0.05%)

% Load WTI dataset (cached automatically to data/DATA_WTI_cache.mat)
wtiData = load_wti_data();

%% ========================================================================
%  POINT i: Law equivalence (Lemma B.1), analyticity strip, additivity
%  ========================================================================
print_table_separator('POINT i: Characteristic Function, Analyticity Strip & Lemma Checks');

% Numerical check of Lemma B.1: phi_t(u) == phi^(z)(u * sigma_t * sqrt(t))
sig_test = 15.0; t_test = 0.5; eta_test = -0.5; k_test = 0.8;
u_test = linspace(-1, 1, 201) + 0.02i;

phi_ft = additive_char_func(u_test, sig_test, t_test, eta_test, k_test, alpha);
phi_z  = additive_char_func(u_test * sig_test * sqrt(t_test), 1.0, 1.0, eta_test, k_test, alpha);
maxErrLemmaB1 = max(abs(phi_ft - phi_z));

[pPlus_z, pMinus_z] = additive_analyticity_strip(eta_test, k_test, alpha, 1.0);
[pPlus_t, pMinus_t] = additive_analyticity_strip(eta_test, k_test, alpha, sig_test * sqrt(t_test));

fprintf('Test parameters: sigma_t = %.2f, t = %.2f, eta = %.2f, k = %.2f, alpha = %.1f\n', ...
    sig_test, t_test, eta_test, k_test, alpha);
fprintf('Lemma B.1 check max |phi_t(u) - phi^(z)(u*sigma_t*sqrt(t))| = %.3e\n', maxErrLemmaB1);
fprintf('Analyticity strip of z  : (-p^+, p^-)     = (%.6f, %.6f)\n', -pPlus_z, pMinus_z);
fprintf('Analyticity strip of f_t: (-p_t^+, p_t^-) = (%.6f, %.6f)\n', -pPlus_t, pMinus_t);

% Verify martingale condition E[f_t] = -i * d/du phi_t(0) = 0 via central FD
hFD = 1e-6;
mean_ft = real(-1i * (additive_char_func(hFD, sig_test, t_test, eta_test, k_test, alpha) ...
                    - additive_char_func(-hFD, sig_test, t_test, eta_test, k_test, alpha)) / (2 * hFD));
var_ft  = real(-(additive_char_func(hFD, sig_test, t_test, eta_test, k_test, alpha) ...
               - 2 + additive_char_func(-hFD, sig_test, t_test, eta_test, k_test, alpha)) / (hFD^2));
var_exact = (sig_test^2) * t_test * (1 + k_test * eta_test^2);
fprintf('Martingale check E[f_t] = %.3e (exact: 0)\n', mean_ft);
fprintf('Variance check Var(f_t) = %.6f (exact sigma_t^2*t*(1+k*eta^2) = %.6f)\n', var_ft, var_exact);

%% ========================================================================
%  POINT ii: Bachelier-Lewis Formula (Eq. 8) via ONE FFT & Validation
%  ========================================================================
print_table_separator('POINT ii: Bachelier-Lewis Formula (One FFT) & Validation');

sig_v = 14.0; t_v = 0.55; B0_v = 0.9996;
eta_v = -0.55; k_v = 0.90;
xGrid_v = linspace(-30, 30, 121)';

% 1) Single-FFT Bachelier-Lewis pricing (timed over 50 runs for stable average)
nRep = 50;
tic;
for r = 1:nRep
    [cFFT, fftInfo] = bachelier_lewis_fft(xGrid_v, t_v, sig_v, eta_v, k_v, alpha, B0_v);
end
timeFFT = toc / nRep;

% 2) Real-space formula (Eq. 9) validation
tic;
cReal = additive_call_realspace(xGrid_v, t_v, sig_v, eta_v, k_v, alpha, B0_v, 'C');
timeReal = toc;

errAbs = abs(cFFT - cReal);
errRel = errAbs ./ max(cReal, 1e-12);

fprintf('FFT parameters: N = 2^%d = %d, a_norm = %.4f (strip [%.4f, %.4f]), a_x = %.4f\n', ...
    fftInfo.M, fftInfo.N, fftInfo.a_norm, -fftInfo.pPlus_z, fftInfo.pMinus_z, fftInfo.a_x);
fprintf('Grid spacing  : dxi = %.5f, dy = %.5f, xiMax = %.2f, yMax = %.2f\n', ...
    fftInfo.dxi, fftInfo.dy, fftInfo.xiMax, fftInfo.yMax);
fprintf('Validation vs real-space (Eq. 9) over %d strikes in [-30, 30]:\n', numel(xGrid_v));
fprintf('  Max absolute error : %.3e USD\n', max(errAbs));
fprintf('  Max relative error : %.3e\n', max(errRel));
fprintf('  Time (1 FFT)       : %.4f ms\n', timeFFT * 1e3);
fprintf('  Time (real-space)  : %.4f ms (speedup: %.1fx)\n', timeReal * 1e3, timeReal / timeFFT);

% 3) Validation against classical Bachelier formula (Eq. 5) as k -> 0+
kLimitVals = [1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8];
cBach = bachelier_call(xGrid_v, t_v, sig_v, B0_v, 'C');
maxDiffBach = zeros(size(kLimitVals));
timeLimit   = zeros(size(kLimitVals));

fprintf('\nConvergence to Bachelier formula as k -> 0+:\n');
fprintf('  %-12s  %-16s  %-14s\n', 'k', 'Max |C_FFT - C_b|', 'Time [ms]');
for idx = 1:numel(kLimitVals)
    kv = kLimitVals(idx);
    tic;
    ck = bachelier_lewis_fft(xGrid_v, t_v, sig_v, eta_v, kv, alpha, B0_v);
    timeLimit(idx) = toc * 1e3;
    maxDiffBach(idx) = max(abs(ck - cBach));
    fprintf('  %-12.1e  %-16.3e  %-14.4f\n', kv, maxDiffBach(idx), timeLimit(idx));
end

fig2 = figure('Name', 'Point ii: Bachelier-Lewis Validation', 'Position', [80 80 1050 420]);
subplot(1, 2, 1);
semilogy(xGrid_v, max(errAbs, 1e-16), 'b-', 'LineWidth', 1.4);
grid on; xlabel('Moneyness x = K - F_0 [USD]'); ylabel('|C_{FFT} - C_{real}| [USD]');
title('Bachelier-Lewis FFT vs Real-Space (Eq. 9)');

subplot(1, 2, 2);
loglog(kLimitVals, maxDiffBach, 'ro-', 'LineWidth', 1.5, 'MarkerFaceColor', 'r');
grid on; xlabel('k'); ylabel('max_x |C_{FFT}(x; k) - C_b(x)| [USD]');
title('Convergence to Bachelier Formula as k \rightarrow 0^+');
save_project_figure(fig2, 'fig_ii_lewis_validation.png');

%% ========================================================================
%  POINT iii: Normal Implied Volatility & I0, I0', I0'' (Eq. 14)
%  ========================================================================
print_table_separator('POINT iii: Normal Implied Volatility & ATM Derivatives (Eq. 14)');

[I0_an, I0p_an, I0pp_an] = additive_atm_derivatives(eta_v, k_v, alpha);

% Check against central finite differences of I(y) around y = 0
hY = 1e-4;
yStencil = [-hY; 0; hY];
I_stencil = additive_implied_vol(yStencil, eta_v, k_v, alpha, 'y', struct('method', 'realspace'));
I0_fd   = I_stencil(2);
I0p_fd  = (I_stencil(3) - I_stencil(1)) / (2 * hY);
I0pp_fd = (I_stencil(3) - 2 * I_stencil(2) + I_stencil(1)) / (hY^2);

% Also check using FFT implied vol
I_stencil_fft = additive_implied_vol(yStencil, eta_v, k_v, alpha, 'y', struct('method', 'fft'));
I0p_fft  = (I_stencil_fft(3) - I_stencil_fft(1)) / (2 * hY);
I0pp_fft = (I_stencil_fft(3) - 2 * I_stencil_fft(2) + I_stencil_fft(1)) / (hY^2);

fprintf('Parameters: eta = %.2f, k = %.2f, alpha = %.1f (FD step h = %.0e)\n', eta_v, k_v, alpha, hY);
fprintf('  Quantity   Eq. (14)        FD (real-space)   |Diff RS|     FD (FFT)          |Diff FFT|\n');
fprintf('  I0         %+.10f   %+.10f     %.3e     %+.10f     %.3e\n', ...
    I0_an, I0_fd, abs(I0_an - I0_fd), I_stencil_fft(2), abs(I0_an - I_stencil_fft(2)));
fprintf('  I0''        %+.10f   %+.10f     %.3e     %+.10f     %.3e\n', ...
    I0p_an, I0p_fd, abs(I0p_an - I0p_fd), I0p_fft, abs(I0p_an - I0p_fft));
fprintf('  I0''''       %+.10f   %+.10f     %.3e     %+.10f     %.3e\n', ...
    I0pp_an, I0pp_fd, abs(I0pp_an - I0pp_fd), I0pp_fft, abs(I0pp_an - I0pp_fft));

% Parameter roles: sigma_t (level), eta (skew), k (convexity)
yPlot = linspace(-3, 3, 121)';
fig3 = figure('Name', 'Point iii: Smile Parameter Sensitivity', 'Position', [80 80 1200 380]);

subplot(1, 3, 1); hold on; grid on;
for sVal = [10, 15, 20]
    xP = yPlot * sVal * sqrt(t_v);
    I_y = additive_implied_vol(yPlot, eta_v, k_v, alpha, 'y');
    plot(xP, sVal * I_y, 'LineWidth', 1.5, 'DisplayName', sprintf('\\sigma_t = %g', sVal));
end
xlabel('x = K - F_0 [USD]'); ylabel('$\mathcal{I}_t(x)$ [USD/$\sqrt{\mathrm{yr}}$]', 'Interpreter', 'latex');
title('\sigma_t Controls Level'); legend('Location', 'best');

subplot(1, 3, 2); hold on; grid on;
for eVal = [-1.0, 0.0, 1.0]
    I_y = additive_implied_vol(yPlot, eVal, 0.8, alpha, 'y');
    plot(yPlot, I_y, 'LineWidth', 1.5, 'DisplayName', sprintf('\\eta = %+.1f', eVal));
end
xlabel('y = x / (\sigma_t \surd t)'); ylabel('I(y)');
title('\eta Controls Skew (Symmetry)'); legend('Location', 'best');

subplot(1, 3, 3); hold on; grid on;
for kVal = [0.05, 0.5, 1.5, 3.0]
    I_y = additive_implied_vol(yPlot, 0.0, kVal, alpha, 'y');
    plot(yPlot, I_y, 'LineWidth', 1.5, 'DisplayName', sprintf('k = %.2f', kVal));
end
xlabel('y = x / (\sigma_t \surd t)'); ylabel('I(y)');
title('k Controls Convexity (Vol-of-Vol)'); legend('Location', 'best');
save_project_figure(fig3, 'fig_iii_smile_sensitivity.png');

%% ========================================================================
%  POINT iv: Cascade Calibration, Steps 1-2 (Value Date: 29 April 2020)
%  ========================================================================
print_table_separator('POINT iv: Cascade Calibration Steps 1-2 (29 April 2020)');

surfOpts29 = struct('effr', effr, 'excludeFirst', 'always', 'maxAbsMoneyness', 30.0);
surf29 = extract_market_surface(wtiData, valueDate, surfOpts29);

disp(surf29.allExpiries(:, {'CODE','EXPIR_DATE','t','nPairs','F0','B0','rImplied','spreadBps','R2','sigmaATM','totalVarATM','nOTM30'}));

% Check monotonicity of (sigma_t^ATM)^2 * t (hence sigma_t^2 * t)
totVarAll   = surf29.allExpiries.totalVarATM;
totVarCalib = surf29.calibExpiries.totalVarATM;
fprintf('First expiry (JUN20): implied rate = %.4f%% (spread over EFFR 0.05%% = %+.1f bps) -> EXCLUDED.\n', ...
    surf29.allExpiries.rImplied(1)*100, surf29.allExpiries.spreadBps(1));
fprintf('Remaining 8 expiries: avg implied rate = %.4f%% (avg spread = %+.2f bps).\n', ...
    mean(surf29.calibExpiries.rImplied)*100, mean(surf29.calibExpiries.spreadBps));
fprintf('Check (sigma_t^ATM)^2 * t strictly increasing (all 9 expiries)   : %d\n', all(diff(totVarAll) > 0));
fprintf('Check (sigma_t^ATM)^2 * t strictly increasing (calib 8 expiries) : %d\n', all(diff(totVarCalib) > 0));
fprintf('Total OTM quotes (calib expiries): %d (all), %d (|x| <= 30 USD).\n', ...
    height(surf29.allOTM), height(surf29.calibOTM));

fig4 = figure('Name', 'Point iv: Option-Implied Rates & ATM Term Structure', 'Position', [80 80 1200 380]);
subplot(1, 3, 1); hold on; grid on;
plot(surf29.allExpiries.t, surf29.allExpiries.rImplied * 100, 'gs--', 'LineWidth', 1.5, 'MarkerFaceColor', 'g', 'DisplayName', 'Option-implied rate');
yline(effr * 100, 'b-', 'LineWidth', 1.5, 'DisplayName', 'EFFR (~0.05%)');
xlabel('Time to maturity t [yr]'); ylabel('Continuously compounded rate [%]');
title('Option-Implied Rates vs EFFR (cf. Fig. 6)'); legend('Location', 'best');

subplot(1, 3, 2); hold on; grid on;
plot(surf29.allExpiries.t, surf29.allExpiries.sigmaATM, 'ro-', 'LineWidth', 1.5, 'MarkerFaceColor', 'r', 'DisplayName', 'All expiries');
plot(surf29.calibExpiries.t, surf29.calibExpiries.sigmaATM, 'bs-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b', 'DisplayName', 'Calibrated (excl. JUN20)');
xlabel('Time to maturity t [yr]'); ylabel('\sigma_t^{ATM} [USD/\surd yr]');
title('ATM Normal Volatility Term Structure'); legend('Location', 'best');

subplot(1, 3, 3); hold on; grid on;
plot([0; surf29.calibExpiries.t], [0; totVarCalib], 'bo-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
xlabel('Time to maturity t [yr]'); ylabel('(\sigma_t^{ATM})^2 t [USD^2]');
title('ATM Total Variance (Strictly Increasing)');
save_project_figure(fig4, 'fig_iv_rates_and_atm.png');

%% ========================================================================
%  POINT v: Initial Guesses from Tails (Prop. 2.9) and ATM (Prop. 2.8)
%  ========================================================================
print_table_separator('POINT v: Initial Guesses from Tails & ATM Expansion');

tailGuess = initial_guess_tails(surf29.allOTM, alpha, 1.0);
atmGuess  = initial_guess_atm(surf29.allOTM, alpha, 0.75);

fprintf('Pooled OTM wings (|chi| >= 1): nRight = %d (max chi = %.2f), nLeft = %d (max |chi| = %.2f)\n', ...
    tailGuess.nRight, tailGuess.maxChiRight, tailGuess.nLeft, tailGuess.maxChiLeft);
fprintf('\nTail regression WITH intercept (I_hat^2 = c + beta*|chi|):\n');
fprintf('  Right wing: beta^+ = %.6f, c^+ = %.4f, R^2 = %.4f\n', ...
    tailGuess.withIntercept.betaPlus, tailGuess.withIntercept.cPlus, tailGuess.withIntercept.R2Plus);
fprintf('  Left wing : beta^- = %.6f, c^- = %.4f, R^2 = %.4f\n', ...
    tailGuess.withIntercept.betaMinus, tailGuess.withIntercept.cMinus, tailGuess.withIntercept.R2Minus);
fprintf('  Approx (I0=1): eta = %+.5f, k = %.5f\n', ...
    tailGuess.withIntercept.approx.eta, tailGuess.withIntercept.approx.k);
fprintf('  Exact  (1D)  : eta = %+.5f, k = %.5f, I0 = %.5f (p+/p- = %.5f == beta-/beta+ = %.5f)\n', ...
    tailGuess.withIntercept.exact.eta, tailGuess.withIntercept.exact.k, tailGuess.withIntercept.exact.I0, ...
    tailGuess.withIntercept.exact.ratio_pPlus_pMinus, tailGuess.withIntercept.exact.ratio_betaMinus_betaPlus);

fprintf('\nTail regression WITHOUT intercept (I_hat^2 = beta*|chi|):\n');
fprintf('  Right wing: beta^+ = %.6f, R^2 = %.4f\n', ...
    tailGuess.noIntercept.betaPlus, tailGuess.noIntercept.R2Plus);
fprintf('  Left wing : beta^- = %.6f, R^2 = %.4f\n', ...
    tailGuess.noIntercept.betaMinus, tailGuess.noIntercept.R2Minus);
fprintf('  Approx (I0=1): eta = %+.5f, k = %.5f\n', ...
    tailGuess.noIntercept.approx.eta, tailGuess.noIntercept.approx.k);
fprintf('  Exact  (1D)  : eta = %+.5f, k = %.5f, I0 = %.5f\n', ...
    tailGuess.noIntercept.exact.eta, tailGuess.noIntercept.exact.k, tailGuess.noIntercept.exact.I0);

fprintf('\nATM quadratic expansion (|chi| <= %.2f, n = %d quotes):\n', atmGuess.chiMax, atmGuess.nPoints);
fprintf('  Constrained (I_hat(0)=1): skew s1 = %+.5f, curv s2 = %+.5f, R^2 = %.4f -> eta = %+.5f, k = %.5f (res = %.2e)\n', ...
    atmGuess.skew, atmGuess.curvature, atmGuess.R2, atmGuess.eta, atmGuess.k, atmGuess.residualNorm);
fprintf('  Unconstrained           : c0 = %.5f, s1 = %+.5f, s2 = %+.5f, R^2 = %.4f -> eta = %+.5f, k = %.5f\n', ...
    atmGuess.unconstrained.c0, atmGuess.unconstrained.skew, atmGuess.unconstrained.curvature, ...
    atmGuess.unconstrained.R2, atmGuess.unconstrained.eta, atmGuess.unconstrained.k);

% Diagnostic plots for Point v (pooled smile on chi axis, tail linearity, ATM fit)
fig5 = figure('Name', 'Point v: Initial Guesses (Tails vs ATM)', 'Position', [60 60 1250 400]);

subplot(1, 3, 1); hold on; grid on;
scatter(surf29.allOTM.chi, surf29.allOTM.Ihat.^2, 16, 'k', 'filled', 'MarkerFaceAlpha', 0.45, 'DisplayName', 'Market OTM quotes');
chiR = linspace(1, tailGuess.maxChiRight, 50);
chiL = linspace(-tailGuess.maxChiLeft, -1, 50);
plot(chiR, tailGuess.withIntercept.cPlus  + tailGuess.withIntercept.betaPlus  * abs(chiR), 'r-',  'LineWidth', 1.8, 'DisplayName', 'OLS w/ intercept');
plot(chiL, tailGuess.withIntercept.cMinus + tailGuess.withIntercept.betaMinus * abs(chiL), 'r-',  'LineWidth', 1.8, 'HandleVisibility', 'off');
plot(chiR, tailGuess.noIntercept.betaPlus  * abs(chiR), 'b--', 'LineWidth', 1.6, 'DisplayName', 'OLS no intercept');
plot(chiL, tailGuess.noIntercept.betaMinus * abs(chiL), 'b--', 'LineWidth', 1.6, 'HandleVisibility', 'off');
xlabel('$\chi = x / (\sigma_t^{\mathrm{ATM}}\sqrt{t})$', 'Interpreter', 'latex');
ylabel('$\hat{I}(\chi)^2$', 'Interpreter', 'latex');
title('Tail Regression on $|\chi| \ge 1$', 'Interpreter', 'latex'); legend('Location', 'best');

subplot(1, 3, 2); hold on; grid on;
maskTail = abs(surf29.allOTM.chi) >= 1;
scatter(surf29.allOTM.chi(maskTail), (surf29.allOTM.Ihat(maskTail).^2) ./ abs(surf29.allOTM.chi(maskTail)), ...
    16, 'k', 'filled', 'MarkerFaceAlpha', 0.5, 'DisplayName', '$\hat{I}^2 / |\chi|$ (market)');
yline(tailGuess.withIntercept.betaPlus,  'r-',  'LineWidth', 1.4, 'DisplayName', '$\beta^+$ (w/ int)');
yline(tailGuess.withIntercept.betaMinus, 'b--', 'LineWidth', 1.4, 'DisplayName', '$\beta^-$ (w/ int)');
xlabel('$\chi$', 'Interpreter', 'latex'); ylabel('$\hat{I}(\chi)^2 / |\chi|$', 'Interpreter', 'latex');
title('Asymptotic Regime Check'); legend('Location', 'best', 'Interpreter', 'latex');

subplot(1, 3, 3); hold on; grid on;
maskATM = abs(surf29.allOTM.chi) <= 0.75;
scatter(surf29.allOTM.chi(maskATM), surf29.allOTM.Ihat(maskATM), 18, 'k', 'filled', 'MarkerFaceAlpha', 0.5, 'DisplayName', 'Market (|\chi| \leq 0.75)');
chiATM = linspace(-0.75, 0.75, 100);
plot(chiATM, 1 + atmGuess.skew * chiATM + 0.5 * atmGuess.curvature * chiATM.^2, 'm-', 'LineWidth', 1.8, 'DisplayName', 'Quadratic fit (ATM)');
plot(chiATM, additive_implied_vol(chiATM, atmGuess.eta, atmGuess.k, alpha, 'chi'), 'b--', 'LineWidth', 1.5, 'DisplayName', 'Model at ATM guess');
xlabel('$\chi$', 'Interpreter', 'latex'); ylabel('$\hat{I}(\chi)$', 'Interpreter', 'latex');
title('ATM Expansion Fit (Prop. 2.8)'); legend('Location', 'best');
save_project_figure(fig5, 'fig_v_initial_guesses.png');

%% ========================================================================
%  POINT vi: Cascade Calibration, Step 3 (Optimization & Smile Fit)
%  ========================================================================
print_table_separator('POINT vi: Cascade Calibration Step 3 (|x| <= 30 USD)');

starts = { ...
    'Tails (w/ int, exact)',  tailGuess.withIntercept.exact.eta, tailGuess.withIntercept.exact.k; ...
    'Tails (no int, exact)',  tailGuess.noIntercept.exact.eta,   tailGuess.noIntercept.exact.k; ...
    'ATM expansion',          atmGuess.eta,                      atmGuess.k; ...
    'Naive (0, 1.0)',         0.0,                               1.0 ...
};

nStarts = size(starts, 1);
calResults = cell(nStarts, 1);
summaryRows = cell(nStarts, 9);

for s = 1:nStarts
    lbl = starts{s, 1};
    e0  = starts{s, 2};
    k0  = starts{s, 3};
    cRes = calibrate_cascade(surf29.calibOTM, e0, k0, alpha);
    calResults{s} = cRes;
    summaryRows(s, :) = {string(lbl), e0, k0, cRes.rmseInit, cRes.eta, cRes.k, ...
        cRes.rmseFinal, cRes.nFevals, cRes.elapsedTime};
end

calSummaryTbl = cell2table(summaryRows, 'VariableNames', ...
    {'StartPoint','eta0','k0','RMSE_Init','eta_Star','k_Star','RMSE_Final','nFevals','Time_s'});
disp(calSummaryTbl);

% Select best calibrated parameters (all starting points converge to same optimum)
[~, bestIdx] = min(calSummaryTbl.RMSE_Final);
cal29 = calResults{bestIdx};
etaStar = cal29.eta;
kStar   = cal29.k;
I0Star  = cal29.I0;

% Compute sigma_t = sigma_t^ATM / I0 and confirm sigma_t^2 * t is strictly increasing
sigma_t_calib   = surf29.calibExpiries.sigmaATM / I0Star;
totalVar_calib  = (sigma_t_calib.^2) .* surf29.calibExpiries.t;
fprintf('Calibrated additive Bachelier (alpha = %.1f): eta* = %+.6f, k* = %.6f, I0* = %.6f, RMSE = %.5f USD\n', ...
    alpha, etaStar, kStar, I0Star, cal29.rmseFinal);
fprintf('Check sigma_t^2 * t strictly increasing: %d\n', all(diff(totalVar_calib) > 0));
disp(cal29.rmsePerExpiry);

% Plot 1: Objective function (RMSE) in the (eta, ln k) plane
etaGrid = linspace(etaStar - 1.5, etaStar + 1.5, 45);
lnkGrid = linspace(log(kStar) - 1.8, log(kStar) + 1.8, 45);
[EE, LL] = meshgrid(etaGrid, lnkGrid);
Z_rmse = zeros(size(EE));
fastFFT = struct('M', 11);
for i = 1:numel(EE)
    [~, Z_rmse(i)] = calibration_objective(EE(i), exp(LL(i)), surf29.calibOTM, alpha, fastFFT);
end

fig6a = figure('Name', 'Point vi: Objective Function in (eta, ln k) Plane', 'Position', [80 80 760 540]);
contourf(EE, LL, log10(Z_rmse), 28, 'LineColor', 'none'); colorbar; hold on;
contour(EE, LL, Z_rmse, [cal29.rmseFinal*1.05, cal29.rmseFinal*1.2, cal29.rmseFinal*1.5, ...
    cal29.rmseFinal*2, cal29.rmseFinal*3], 'w-', 'LineWidth', 0.9, 'ShowText', 'on');
plot(etaStar, log(kStar), 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r', 'DisplayName', 'Calibrated optimum');
markers = {'go','cs','md','ko'};
for s = 1:nStarts
    plot(starts{s, 2}, log(starts{s, 3}), markers{s}, 'MarkerSize', 9, 'LineWidth', 1.8, ...
        'DisplayName', starts{s, 1});
end
xlabel('\eta'); ylabel('ln(k)');
title('Cascade Calibration Objective log_{10}(RMSE) in (\eta, ln k) Plane');
legend('Location', 'best'); grid on;
save_project_figure(fig6a, 'fig_vi_objective_landscape.png');

% Plot 2: RMSE per expiry (cf. Fig. 9)
fig6b = figure('Name', 'Point vi: RMSE per Expiry', 'Position', [80 80 720 420]);
plot(cal29.rmsePerExpiry.t, cal29.rmsePerExpiry.RMSE, 'bo-', 'LineWidth', 1.6, 'MarkerFaceColor', 'b');
grid on; xlabel('Time to maturity t [yr]'); ylabel('RMSE [USD]');
title('Additive Bachelier Calibration RMSE per Expiry (29 April 2020, cf. Fig. 9)');
text(cal29.rmsePerExpiry.t, cal29.rmsePerExpiry.RMSE + 0.005, cal29.rmsePerExpiry.CODE, ...
    'HorizontalAlignment', 'center', 'FontSize', 8);
save_project_figure(fig6b, 'fig_vi_rmse_per_expiry.png');

% Plot 3: Model vs Market Smiles for all 8 calibrated expiries (cf. Fig. 8)
fig6c = figure('Name', 'Point vi: Model vs Market Smiles (cf. Fig. 8)', 'Position', [40 40 1300 700]);
nCalExp = numel(surf29.calibDetails);
for i = 1:nCalExp
    det = surf29.calibDetails(i);
    otm30 = det.otm(abs(det.otm.x) <= 30, :);
    xLine = linspace(min(otm30.x), max(otm30.x), 80)';
    chiLine = xLine / (det.sigmaATM * sqrt(det.t));
    ivMod = det.sigmaATM * additive_implied_vol(chiLine, etaStar, kStar, alpha, 'chi');

    subplot(2, 4, i); hold on; grid on;
    plot(otm30.x, otm30.IV, 'r-', 'LineWidth', 1.6, 'DisplayName', 'Market');
    plot(xLine, ivMod, 'b.', 'MarkerSize', 9, 'DisplayName', 'Additive Bach.');
    xlim([-30, 30]);
    xlabel('x [USD]'); ylabel('$\mathcal{I}_t(x)$', 'Interpreter', 'latex');
    title(sprintf('%s (t=%.2f yr, RMSE=%.3f)', det.code, det.t, cal29.rmsePerExpiry.RMSE(i)));
    if i == 1
        legend('Location', 'best');
    end
end
sgtitle('Model vs Market Normal Implied Volatility Smiles (29 April 2020, cf. Fig. 8)');
save_project_figure(fig6c, 'fig_vi_model_vs_market_smiles.png');

%% ========================================================================
%  POINT vii: Fast Monte Carlo Simulation (Azzone & Baviera 2023)
%  ========================================================================
print_table_separator('POINT vii: Fast Monte Carlo (Lewis-FFT-S) & DEC20 Repricing Check');

% Retrieve DEC20 expiry info
idxDEC20 = find(surf29.calibExpiries.CODE == "DEC20", 1);
dec20Det = surf29.calibDetails(idxDEC20);
T_DEC20  = dec20Det.t;
F0_DEC20 = dec20Det.F0;
B0_DEC20 = dec20Det.B0;

% Business day monitoring grid for Point viii (Oct 19, 2020 to DEC20 option expiry Nov 17, 2020)
monDatesDEC20 = cme_business_days(datetime(2020, 10, 19), dec20Det.expirDate);
monTimesDEC20 = days(monDatesDEC20 - valueDate) / 365.0; % ACT/365; ends at T_DEC20

Nsim_MC = 2e5;
mcOpts = struct('M', 14, 'interpMethod', 'spline', 'seed', 20200429, 'antithetic', false);

[fPathsDEC20, mcInfoDEC20] = simulate_additive_paths( ...
    monTimesDEC20, surf29.calibExpiries.t, totalVar_calib, ...
    etaStar, kStar, alpha, Nsim_MC, mcOpts);

fprintf('Simulated %d paths over %d discrete time steps up to DEC20 expiry (t = %.4f yr):\n', ...
    Nsim_MC, numel(monTimesDEC20), T_DEC20);
fprintf('  Total time: %.3f s (FFT CDFs: %.3f s, Spline sampling: %.3f s)\n', ...
    mcInfoDEC20.totalTime, mcInfoDEC20.cdfTime, mcInfoDEC20.sampleTime);

% Reprice DEC20 European OTM options (|x| <= 30) and check 95% MC confidence intervals
dec20OTM30 = dec20Det.otm(abs(dec20Det.otm.x) <= 30, :);
fT_DEC20   = fPathsDEC20(:, end);
sigma_DEC20 = dec20Det.sigmaATM / I0Star;

exactDEC20 = bachelier_lewis_fft(dec20OTM30.x, T_DEC20, sigma_DEC20, etaStar, kStar, alpha, B0_DEC20, struct('optType', 'OTM'));

nK_dec = height(dec20OTM30);
mcPrices = zeros(nK_dec, 1);
mcSE     = zeros(nK_dec, 1);
zCrit95  = sqrt(2) * erfcinv(0.05);

for i = 1:nK_dec
    xi = dec20OTM30.x(i);
    if dec20OTM30.PUTCALLIND(i) == "C"
        payoff = B0_DEC20 * max(fT_DEC20 - xi, 0);
    else
        payoff = B0_DEC20 * max(xi - fT_DEC20, 0);
    end
    mcPrices(i) = mean(payoff);
    mcSE(i)     = std(payoff) / sqrt(Nsim_MC);
end

ciLo = mcPrices - zCrit95 * mcSE;
ciHi = mcPrices + zCrit95 * mcSE;
inCI = (exactDEC20 >= ciLo) & (exactDEC20 <= ciHi);
zScore = (mcPrices - exactDEC20) ./ max(mcSE, eps);

fprintf('DEC20 European OTM repricing check (%d options, |x| <= 30 USD):\n', nK_dec);
fprintf('  Inside 95%% CI : %d / %d (%.1f%%)\n', sum(inCI), nK_dec, 100 * mean(inCI));
fprintf('  Max |MC - Exact| : %.5f USD (max |z-score| = %.2f)\n', max(abs(mcPrices - exactDEC20)), max(abs(zScore)));
fprintf('  Sample E[f_T] = %+.5f (exact 0), Sample Std(f_T) = %.4f (exact %.4f)\n', ...
    mean(fT_DEC20), std(fT_DEC20), sqrt(totalVar_calib(idxDEC20) * (1 + kStar * etaStar^2)));

fig7 = figure('Name', 'Point vii: DEC20 MC Repricing Check', 'Position', [80 80 1050 420]);
subplot(1, 2, 1); hold on; grid on;
plot(dec20OTM30.x, exactDEC20, 'b-', 'LineWidth', 1.6, 'DisplayName', 'Exact (Bachelier-Lewis FFT)');
errorbar(dec20OTM30.x(1:3:end), mcPrices(1:3:end), zCrit95 * mcSE(1:3:end), 'ro', ...
    'MarkerSize', 4, 'DisplayName', 'MC (95% CI, every 3rd strike)');
xlabel('Moneyness x = K - F_0 [USD]'); ylabel('OTM Option Price [USD]');
title('DEC20 European OTM Options: Exact vs Fast MC'); legend('Location', 'best');

subplot(1, 2, 2); hold on; grid on;
plot(dec20OTM30.x, mcPrices - exactDEC20, 'b.-', 'LineWidth', 1.2, 'DisplayName', 'MC - Exact');
plot(dec20OTM30.x,  zCrit95 * mcSE, 'r--', 'LineWidth', 1.2, 'DisplayName', '\pm 95% CI band');
plot(dec20OTM30.x, -zCrit95 * mcSE, 'r--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(0, 'k:');
xlabel('Moneyness x = K - F_0 [USD]'); ylabel('MC - Exact [USD]');
title(sprintf('Pricing Error & 95%% CI (Coverage: %.1f%%)', 100 * mean(inCI))); legend('Location', 'best');
save_project_figure(fig7, 'fig_vii_mc_repricing_dec20.png');

%% ========================================================================
%  POINT viii: Average Price Call on DEC20 Futures (with Control Variate)
%  ========================================================================
print_table_separator('POINT viii: DEC20 Average Price Call (MC + CV vs Bachelier Closed Form)');

xAsian = [-10; -5; 0; 5; 10];
K_Asian = F0_DEC20 + xAsian;

% Exact European call prices at DEC20 option expiry for control variate
euroExactDEC20 = bachelier_lewis_fft(xAsian, T_DEC20, sigma_DEC20, etaStar, kStar, alpha, B0_DEC20, struct('optType', 'C'));

% MC pricing with European call control variate
asianMC_DEC20 = price_average_option_mc(fPathsDEC20, F0_DEC20, F0_DEC20, B0_DEC20, K_Asian, euroExactDEC20);

% Closed-form Bachelier model with time-dependent ATM volatility
[asianBach_DEC20, stdA_Bach] = bachelier_asian_call( ...
    K_Asian, F0_DEC20, B0_DEC20, monTimesDEC20, ...
    surf29.calibExpiries.t, surf29.calibExpiries.sigmaATM);

% Combine into a clean comparison table
asianCompDEC20 = asianMC_DEC20;
asianCompDEC20.Bachelier_Closed = asianBach_DEC20;
asianCompDEC20.Diff_Add_vs_Bach = asianMC_DEC20.MC_CV - asianBach_DEC20;
asianCompDEC20.Euro_Exact       = euroExactDEC20;

fprintf('Monitoring window: %s to %s (%d CME business days)\n', ...
    datestr(monDatesDEC20(1), 'yyyy-mm-dd'), datestr(monDatesDEC20(end), 'yyyy-mm-dd'), numel(monDatesDEC20));
fprintf('DEC20 synthetic forward F0 = %.4f USD, B0 = %.6f, Bachelier Std(A) = %.4f USD\n', ...
    F0_DEC20, B0_DEC20, stdA_Bach);
disp(asianCompDEC20(:, {'Strike','Moneyness','MC_Crude','SE_Crude','MC_CV','SE_CV','VRF','Bachelier_Closed','Diff_Add_vs_Bach'}));

fig8 = figure('Name', 'Point viii: DEC20 Average Price Call', 'Position', [80 80 1050 420]);
subplot(1, 2, 1); hold on; grid on;
plot(xAsian, asianCompDEC20.MC_CV, 'bo-', 'LineWidth', 1.6, 'MarkerFaceColor', 'b', 'DisplayName', 'Additive Bachelier (MC-CV)');
plot(xAsian, asianCompDEC20.Bachelier_Closed, 'rs--', 'LineWidth', 1.5, 'MarkerFaceColor', 'r', 'DisplayName', 'Bachelier (time-dep ATM vol)');
plot(xAsian, euroExactDEC20, 'k:', 'LineWidth', 1.4, 'DisplayName', 'European Call (Additive Bach.)');
xlabel('Moneyness K - F_0 [USD]'); ylabel('Call Price [USD]');
title('DEC20 Average Price Call vs Bachelier & European'); legend('Location', 'best');

subplot(1, 2, 2); hold on; grid on;
bar(xAsian, asianCompDEC20.Diff_Add_vs_Bach, 0.5, 'FaceColor', [0.2 0.45 0.8]);
errorbar(xAsian, asianCompDEC20.Diff_Add_vs_Bach, zCrit95 * asianCompDEC20.SE_CV, 'k.', 'LineWidth', 1.3);
yline(0, 'k-');
xlabel('Moneyness K - F_0 [USD]'); ylabel('Additive - Bachelier [USD]');
title('Price Difference: Additive Bachelier minus Time-Dep Bachelier');
save_project_figure(fig8, 'fig_viii_asian_dec20.png');

%% ========================================================================
%  POINT ix [Facultative]: Negative Prices (JUN20, SEP20, DEC20)
%  ========================================================================
print_table_separator('POINT ix [Facultative]: Negative Futures Probabilities & K=0 Put Prices');

targetCodes = ["JUN20", "SEP20", "DEC20"];
negRows = cell(numel(targetCodes), 10);

for i = 1:numel(targetCodes)
    idxAll = find(surf29.allExpiries.CODE == targetCodes(i), 1);
    d = surf29.allDetails(idxAll);
    ns = additive_neg_price_stats(d.F0, d.B0, d.t, d.sigmaATM, etaStar, kStar, alpha);
    negRows(i, :) = {d.code, d.t, d.F0, d.sigmaATM, ...
        ns.prob_additive*100, ns.prob_bachelier*100, ns.prob_black*100, ...
        ns.put0_additive, ns.put0_bachelier, ns.put0_black};
end

negTbl = cell2table(negRows, 'VariableNames', ...
    {'CODE','t','F0','sigmaATM','ProbNeg_Add_Pct','ProbNeg_Bach_Pct','ProbNeg_Black_Pct', ...
     'Put0_Add_USD','Put0_Bach_USD','Put0_Black_USD'});
disp(negTbl);

fig9 = figure('Name', 'Point ix: Negative Price Probabilities & K=0 Put', 'Position', [80 80 1000 400]);
subplot(1, 2, 1);
bar(categorical(negTbl.CODE, negTbl.CODE), [negTbl.ProbNeg_Add_Pct, negTbl.ProbNeg_Bach_Pct]);
grid on; ylabel('P(F_T < 0) [%]'); title('Probability of Negative Futures at Expiry');
legend({'Additive Bachelier', 'Bachelier (ATM vol)'}, 'Location', 'best');

subplot(1, 2, 2);
bar(categorical(negTbl.CODE, negTbl.CODE), [negTbl.Put0_Add_USD, negTbl.Put0_Bach_USD]);
grid on; ylabel('Put Price at K = 0 [USD]'); title('Zero-Strike Put Option Value');
legend({'Additive Bachelier', 'Bachelier (ATM vol)'}, 'Location', 'best');
save_project_figure(fig9, 'fig_ix_negative_prices.png');

%% ========================================================================
%  POINT x [Facultative]: Benchmarks (alpha=0, Levy Bachelier, Slice-by-Slice)
%  ========================================================================
print_table_separator('POINT x [Facultative]: Benchmarks (alpha=0, Levy, Slice-by-Slice)');

% 1) Calibrate Additive Bachelier for alpha = 0 (VG case)
cal29_a0 = calibrate_cascade(surf29.calibOTM, etaStar, kStar, 0.0);

% 2) Global 3-parameter Levy Bachelier model (Eq. 23) for alpha = 1/2 and alpha = 0
levy_a5 = calibrate_levy_bachelier(surf29, 0.5);
levy_a0 = calibrate_levy_bachelier(surf29, 0.0);

% 3) Slice-by-slice calibration for alpha = 1/2 and alpha = 0
slice_a5 = calibrate_slice_by_slice(surf29, 0.5, etaStar, kStar);
slice_a0 = calibrate_slice_by_slice(surf29, 0.0, cal29_a0.eta, cal29_a0.k);

benchTbl = table( ...
    ["Additive Bachelier (alpha=1/2)"; "Levy Bachelier (alpha=1/2)"; "Slice-by-Slice (alpha=1/2)"; ...
     "Additive Bachelier (alpha=0)";   "Levy Bachelier (alpha=0)";   "Slice-by-Slice (alpha=0)"], ...
    [cal29.rmseFinal; levy_a5.rmseFinal; slice_a5.rmseFinal; ...
     cal29_a0.rmseFinal; levy_a0.rmseFinal; slice_a0.rmseFinal], ...
    [cal29.eta; levy_a5.etaHat; NaN; cal29_a0.eta; levy_a0.etaHat; NaN], ...
    [cal29.k;   levy_a5.kHat;   NaN; cal29_a0.k;   levy_a0.kHat;   NaN], ...
    [NaN;       levy_a5.sigmaHat; NaN; NaN;        levy_a0.sigmaHat; NaN], ...
    'VariableNames', {'Model','Surface_RMSE','eta_or_etaHat','k_or_kHat','sigmaHat'} ...
);
disp(benchTbl);
fprintf('\nSlice-by-slice parameters (alpha = 1/2):\n');
disp(slice_a5.slices);

% Plot 1: ATM Vol comparison (cf. Fig. 7) & RMSE per expiry (cf. Fig. 9)
fig10a = figure('Name', 'Point x: Benchmarks ATM Vol & RMSE (cf. Figs. 7 & 9)', 'Position', [80 80 1100 430]);
subplot(1, 2, 1); hold on; grid on;
tExp = surf29.calibExpiries.t;
plot(tExp, surf29.calibExpiries.sigmaATM, 'rs-', 'LineWidth', 1.8, 'MarkerSize', 7, 'DisplayName', 'Market ATM vol');
plot(tExp, surf29.calibExpiries.sigmaATM, 'bo',  'LineWidth', 1.2, 'MarkerSize', 5, 'DisplayName', 'Additive Bach. (exact)');
plot(tExp, levy_a5.rmsePerExpiry.modelATMVol, 'k--', 'LineWidth', 1.6, 'DisplayName', 'Levy Bachelier (\alpha=1/2)');
plot(tExp, levy_a0.rmsePerExpiry.modelATMVol, 'm:',  'LineWidth', 1.6, 'DisplayName', 'Levy Bachelier (\alpha=0)');
xlabel('Time to maturity t [yr]'); ylabel('ATM Normal Vol [USD/\surd yr]');
title('ATM Volatility Term Structure (cf. Fig. 7)'); legend('Location', 'best');

subplot(1, 2, 2); hold on; grid on;
plot(tExp, cal29.rmsePerExpiry.RMSE,     'bo-',  'LineWidth', 1.6, 'MarkerFaceColor', 'b', 'DisplayName', 'Additive Bach. (\alpha=1/2)');
plot(tExp, cal29_a0.rmsePerExpiry.RMSE,  'cs--', 'LineWidth', 1.4, 'DisplayName', 'Additive Bach. (\alpha=0)');
plot(tExp, slice_a5.slices.RMSE,         'g^-.', 'LineWidth', 1.5, 'DisplayName', 'Slice-by-Slice (\alpha=1/2)');
plot(tExp, levy_a5.rmsePerExpiry.RMSE,   'k--',  'LineWidth', 1.6, 'DisplayName', 'Levy Bachelier (\alpha=1/2)');
xlabel('Time to maturity t [yr]'); ylabel('RMSE [USD]');
title('RMSE per Expiry Comparison (cf. Fig. 9)'); legend('Location', 'best');
save_project_figure(fig10a, 'fig_x_benchmarks_rmse_atm.png');

% Plot 2: Slice-by-slice (eta_t, k_t) vs Additive Bachelier (eta, k) (cf. Fig. 10)
fig10b = figure('Name', 'Point x: Slice-by-Slice vs Additive Parameters (cf. Fig. 10)', 'Position', [80 80 780 560]);
subplot(2, 1, 1); hold on; grid on;
yline(etaStar, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Additive Bachelier \eta');
plot(tExp, slice_a5.slices.eta, 'gs--', 'LineWidth', 1.5, 'MarkerFaceColor', 'g', 'DisplayName', 'Slice-by-Slice \eta_t');
xlabel('t [yr]'); ylabel('\eta'); title('Parameter \eta: Additive vs Slice-by-Slice (cf. Fig. 10)');
legend('Location', 'best');

subplot(2, 1, 2); hold on; grid on;
yline(kStar, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Additive Bachelier k');
plot(tExp, slice_a5.slices.k, 'gs--', 'LineWidth', 1.5, 'MarkerFaceColor', 'g', 'DisplayName', 'Slice-by-Slice k_t');
xlabel('t [yr]'); ylabel('k'); title('Parameter k: Additive vs Slice-by-Slice (cf. Fig. 10)');
legend('Location', 'best');
save_project_figure(fig10b, 'fig_x_slice_params.png');

% Plot 3: Model smiles comparison across all 8 expiries (cf. Fig. 8)
fig10c = figure('Name', 'Point x: Benchmark Smiles (cf. Fig. 8)', 'Position', [40 40 1300 700]);
for i = 1:nCalExp
    det = surf29.calibDetails(i);
    otm30 = det.otm(abs(det.otm.x) <= 30, :);
    xLine = linspace(min(otm30.x), max(otm30.x), 60)';
    chiLine = xLine / (det.sigmaATM * sqrt(det.t));

    ivAdd = det.sigmaATM * additive_implied_vol(chiLine, etaStar, kStar, 0.5, 'chi');
    ivSlc = det.sigmaATM * additive_implied_vol(chiLine, slice_a5.slices.eta(i), slice_a5.slices.k(i), 0.5, 'chi');
    pLevy = bachelier_lewis_fft(xLine, det.t, levy_a5.sigmaHat, levy_a5.etaHat*sqrt(det.t), ...
        levy_a5.kHat/det.t, 0.5, det.B0, struct('optType', 'OTM'));
    otTypes = repmat("C", size(xLine)); otTypes(xLine < 0) = "P";
    ivLevy = bachelier_implied_vol(pLevy, xLine, det.t, det.B0, otTypes);

    subplot(2, 4, i); hold on; grid on;
    plot(otm30.x, otm30.IV, 'r-',  'LineWidth', 1.6, 'DisplayName', 'Market');
    plot(xLine, ivAdd,      'b.',  'MarkerSize', 8,   'DisplayName', 'Additive Bach.');
    plot(xLine, ivSlc,      'g-.', 'LineWidth', 1.3, 'DisplayName', 'Slice-by-Slice');
    plot(xLine, ivLevy,     'k--', 'LineWidth', 1.3, 'DisplayName', 'Levy Bach.');
    xlim([-30, 30]); xlabel('x [USD]'); ylabel('$\mathcal{I}_t(x)$', 'Interpreter', 'latex');
    title(sprintf('%s (t=%.2f)', det.code, det.t));
    if i == 1
        legend('Location', 'best');
    end
end
sgtitle('Volatility Smiles: Market vs Additive, Slice-by-Slice & Levy Bachelier (\alpha=1/2)');
save_project_figure(fig10c, 'fig_x_benchmarks_smiles.png');

% 4) Numerical verification of non-vanishing increment CF for alpha = 0 as |u| -> inf
V1_chk = interp_total_variance(monTimesDEC20(1), surf29.calibExpiries.t, (surf29.calibExpiries.sigmaATM/cal29_a0.I0).^2 .* surf29.calibExpiries.t);
V2_chk = interp_total_variance(monTimesDEC20(2), surf29.calibExpiries.t, (surf29.calibExpiries.sigmaATM/cal29_a0.I0).^2 .* surf29.calibExpiries.t);
V1_a5  = interp_total_variance(monTimesDEC20(1), surf29.calibExpiries.t, totalVar_calib);
V2_a5  = interp_total_variance(monTimesDEC20(2), surf29.calibExpiries.t, totalVar_calib);

uDecay = logspace(-1, 3, 250);
[~, lp1_a0] = additive_char_func(uDecay, sqrt(V1_chk), 1, cal29_a0.eta, cal29_a0.k, 0.0);
[~, lp2_a0] = additive_char_func(uDecay, sqrt(V2_chk), 1, cal29_a0.eta, cal29_a0.k, 0.0);
absInc_a0   = abs(exp(lp2_a0 - lp1_a0));
limit_a0    = (V1_chk / V2_chk)^(1 / cal29_a0.k);

[~, lp1_a5] = additive_char_func(uDecay, sqrt(V1_a5), 1, etaStar, kStar, 0.5);
[~, lp2_a5] = additive_char_func(uDecay, sqrt(V2_a5), 1, etaStar, kStar, 0.5);
absInc_a5   = abs(exp(lp2_a5 - lp1_a5));

fprintf('\nIncrement CF tail check (1-day step %s -> %s):\n', ...
    datestr(monDatesDEC20(1), 'yyyy-mm-dd'), datestr(monDatesDEC20(2), 'yyyy-mm-dd'));
fprintf('  alpha = 0  : |phi_{t2}(u)/phi_{t1}(u)| at u=1000 is %.6f vs theoretical atom (V1/V2)^(1/k) = %.6f > 0\n', ...
    absInc_a0(end), limit_a0);
fprintf('  alpha = 1/2: |phi_{t2}(u)/phi_{t1}(u)| at u=1000 is %.3e (exponential decay -> smooth density)\n', ...
    absInc_a5(end));

fig10d = figure('Name', 'Point x: Increment CF Decay (alpha=0 vs alpha=1/2)', 'Position', [80 80 720 420]);
semilogx(uDecay, absInc_a0, 'r-', 'LineWidth', 1.8, 'DisplayName', '\alpha = 0 (VG): |\phi_{t_{j+1}}(u)/\phi_{t_j}(u)|'); hold on;
yline(limit_a0, 'r--', 'LineWidth', 1.3, 'DisplayName', sprintf('Asymptotic limit (V_1/V_2)^{1/k} = %.4f', limit_a0));
semilogx(uDecay, absInc_a5, 'b-', 'LineWidth', 1.8, 'DisplayName', '\alpha = 1/2 (NIG): |\phi_{t_{j+1}}(u)/\phi_{t_j}(u)|');
grid on; xlabel('|u|'); ylabel('|\phi_{t_{j+1}}(u) / \phi_{t_j}(u)|');
title('Increment Characteristic Function Decay: \alpha = 0 (Atom) vs \alpha = 1/2');
legend('Location', 'best');
save_project_figure(fig10d, 'fig_x_alpha0_cf_decay.png');

%% ========================================================================
%  POINT xi [Facultative]: CME October 2020 Calendar-Month Average (Roll)
%  ========================================================================
print_table_separator('POINT xi [Facultative]: CME October 2020 Average Price Option (Roll)');

% Business days in October 2020: NOV20 until Oct 20 (last trading day), then DEC20
octDates = cme_business_days(datetime(2020, 10, 1), datetime(2020, 10, 31));
rollDate = datetime(2020, 10, 20);
isNOV20  = (octDates <= rollDate);
n1_NOV   = sum(isNOV20);
n2_DEC   = sum(~isNOV20);
nOct     = numel(octDates);
octTimes = days(octDates - valueDate) / 365.0; % ACT/365
T_OctPay = octTimes(end); % Payment at last business day of Oct 2020 (2020-10-30)

% Approximate NOV20 forward by linear interpolation in delivery month of SEP20 (m=9) and DEC20 (m=12)
idxSEP20 = find(surf29.calibExpiries.CODE == "SEP20", 1);
F0_SEP20 = surf29.calibExpiries.F0(idxSEP20);
F0_NOV20 = (1/3) * F0_SEP20 + (2/3) * F0_DEC20;

% Effective initial average forward & roll strike shift under common-process assumption
F0_bar_Oct = (n1_NOV * F0_NOV20 + n2_DEC * F0_DEC20) / nOct;
rollShift  = (n1_NOV / nOct) * (F0_NOV20 - F0_DEC20); % A_Oct = F0_DEC20 + rollShift + mean(f)

% Discount factor to Oct 30, 2020 via log-linear interpolation between SEP20 and DEC20
B0_Oct = exp(interp1(surf29.calibExpiries.t, log(surf29.calibExpiries.B0), T_OctPay, 'linear'));

fprintf('October 2020 schedule: %d business days (%d on NOV20 up to Oct 20, %d on DEC20 after Oct 20)\n', ...
    nOct, n1_NOV, n2_DEC);
fprintf('F0(SEP20) = %.4f, F0(DEC20) = %.4f -> F0(NOV20, interp) = %.4f USD\n', F0_SEP20, F0_DEC20, F0_NOV20);
fprintf('Effective average forward F0_bar = %.4f USD (roll strike shift = %+.4f USD), B0(Oct 30) = %.6f\n', ...
    F0_bar_Oct, rollShift, B0_Oct);

% Simulate common process f on October 2020 business days
mcOptsOct = struct('M', 14, 'interpMethod', 'spline', 'seed', 20201001, 'antithetic', false);
[fPathsOct, mcInfoOct] = simulate_additive_paths( ...
    octTimes, surf29.calibExpiries.t, totalVar_calib, ...
    etaStar, kStar, alpha, Nsim_MC, mcOptsOct);

% Price for strikes K = F0_bar_Oct + {-10, -5, 0, 5, 10} USD
xOct = [-10; -5; 0; 5; 10];
K_Oct = F0_bar_Oct + xOct;

% Exact European call at T_OctPay for control variate
V_OctEnd = interp_total_variance(T_OctPay, surf29.calibExpiries.t, totalVar_calib);
sigma_OctEnd = sqrt(V_OctEnd / T_OctPay);
euroExactOct = bachelier_lewis_fft(xOct, T_OctPay, sigma_OctEnd, etaStar, kStar, alpha, B0_Oct, struct('optType', 'C'));

% Rolled contract priced directly on rolled daily futures vs strike-shifted DEC20
asianOctMC = price_average_option_mc(fPathsOct, F0_bar_Oct, F0_bar_Oct, B0_Oct, K_Oct, euroExactOct);

% Direct verification: A_direct = mean([F0_NOV20 + f(:,1:n1), F0_DEC20 + f(:,n1+1:end)], 2)
F_front_Oct = [F0_NOV20 + fPathsOct(:, isNOV20), F0_DEC20 + fPathsOct(:, ~isNOV20)];
A_direct    = mean(F_front_Oct, 2);
A_shifted   = F0_DEC20 + mean(fPathsOct, 2);
maxRollDiff = max(abs((A_direct - K_Oct') - (A_shifted - (K_Oct' - rollShift))), [], 'all');
fprintf('Numerical check: max |(A_rolled - K) - (A_DEC20 - (K - rollShift))| = %.3e\n', maxRollDiff);

% Compare with Bachelier closed-form (time-dependent ATM vol)
[asianOctBach, stdA_OctBach] = bachelier_asian_call( ...
    K_Oct, F0_bar_Oct, B0_Oct, octTimes, ...
    surf29.calibExpiries.t, surf29.calibExpiries.sigmaATM);

asianOctMC.Bachelier_Closed = asianOctBach;
asianOctMC.Diff_Add_vs_Bach = asianOctMC.MC_CV - asianOctBach;
disp(asianOctMC(:, {'Strike','Moneyness','MC_CV','SE_CV','VRF','Bachelier_Closed','Diff_Add_vs_Bach'}));

%% ========================================================================
%  POINT xii [Facultative]: Multi-Date Calibration (23 Apr - 31 Aug 2020)
%  ========================================================================
print_table_separator('POINT xii [Facultative]: Daily Cascade Calibration (23 Apr - 31 Aug 2020)');

multiRes = calibrate_multi_date(wtiData, datetime(2020, 4, 23), datetime(2020, 8, 31), alpha);
dTbl = multiRes.daily;

fprintf('Calibrated %d business dates (23 Apr - 31 Aug 2020) in %.2f s.\n', ...
    height(dTbl), multiRes.elapsedTime);
fprintf('  eta       : mean = %+.4f, std = %.4f, range = [%+.4f, %+.4f]\n', ...
    mean(dTbl.eta), std(dTbl.eta), min(dTbl.eta), max(dTbl.eta));
fprintf('  k         : mean = %.4f, std = %.4f, range = [%.4f, %.4f]\n', ...
    mean(dTbl.k), std(dTbl.k), min(dTbl.k), max(dTbl.k));
fprintf('  RMSE_Opt  : mean = %.4f USD, max = %.4f USD\n', mean(dTbl.RMSE_Opt), max(dTbl.RMSE_Opt));
fprintf('  DeltaRMSE : mean = %.5f USD (%.2f cents), median = %.5f USD, p95 = %.5f USD, max = %.5f USD\n', ...
    multiRes.meanDeltaRMSE, multiRes.meanDeltaRMSE*100, multiRes.medianDeltaRMSE, ...
    multiRes.p95DeltaRMSE, multiRes.maxDeltaRMSE);

expJun20 = datetime(2020, 5, 14);
expSep20 = datetime(2020, 8, 17);

% Plot 1: Spread of option-implied rates over EFFR (cf. Fig. 1)
fig12a = figure('Name', 'Point xii: Implied Rate Spreads (cf. Fig. 1)', 'Position', [80 80 900 420]);
yyaxis left;
plot(dTbl.Date, dTbl.SpreadFirstBps, 'b.-', 'LineWidth', 1.3, 'DisplayName', 'First expiry spread [bps]');
ylabel('First expiry spread over EFFR [bps]');
yyaxis right;
plot(dTbl.Date, dTbl.SpreadRestBps, 'gs--', 'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Avg remaining expiries [bps]');
ylabel('Average remaining expiries spread [bps]');
xline(expJun20, 'k:', 'JUN20 exp', 'LineWidth', 1.2);
xline(expSep20, 'k:', 'SEP20 exp', 'LineWidth', 1.2);
grid on; xlabel('Value Date');
title('Option-Implied Discount Rate Spread over EFFR (cf. Fig. 1)');
legend('Location', 'northwest');
save_project_figure(fig12a, 'fig_xii_rate_spreads.png');

% Plot 2: Evolution of eta and k over time (cf. Figs. 2-3)
fig12b = figure('Name', 'Point xii: Evolution of eta and k (cf. Figs. 2-3)', 'Position', [80 80 900 560]);
subplot(2, 1, 1); hold on; grid on;
plot(dTbl.Date, dTbl.eta, 'b.-', 'LineWidth', 1.4);
xline(expJun20, 'k--', 'JUN20 exp'); xline(expSep20, 'k--', 'SEP20 exp');
ylabel('\eta'); title('Calibrated \eta Across Value Dates (cf. Fig. 2)');

subplot(2, 1, 2); hold on; grid on;
plot(dTbl.Date, dTbl.k, 'r.-', 'LineWidth', 1.4);
xline(expJun20, 'k--', 'JUN20 exp'); xline(expSep20, 'k--', 'SEP20 exp');
xlabel('Value Date'); ylabel('k'); title('Calibrated k Across Value Dates (cf. Fig. 3)');
save_project_figure(fig12b, 'fig_xii_params_evolution.png');

% Plot 3: Parameter stability DeltaRMSE (cf. Fig. 4)
fig12c = figure('Name', 'Point xii: Parameter Stability DeltaRMSE (cf. Fig. 4)', 'Position', [80 80 900 400]);
plot(dTbl.Date(2:end), dTbl.DeltaRMSE(2:end) * 100, 'b.-', 'LineWidth', 1.3); hold on;
xline(expJun20, 'k--', 'JUN20 exp'); xline(expSep20, 'k--', 'SEP20 exp');
grid on; xlabel('Value Date'); ylabel('\Delta RMSE [cents]');
title('1-Day Parameter Stability: \Delta RMSE using Previous Day (\eta, k) (cf. Fig. 4)');
save_project_figure(fig12c, 'fig_xii_delta_rmse.png');

print_table_separator('ALL PROJECT SECTIONS COMPLETED SUCCESSFULLY');
