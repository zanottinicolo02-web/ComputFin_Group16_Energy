function plot_initial_guesses(allOTM, tailGuess, atmGuess, alpha)
% PLOT_INITIAL_GUESSES Plot Point v diagnostic figures for tail and ATM initial guesses.
%
%   plot_initial_guesses(allOTM, tailGuess, atmGuess, alpha)

fig5 = figure('Name', 'Point v: Initial Guesses (Tails vs ATM)', 'Position', [60 60 1250 400]);

subplot(1, 3, 1); hold on; grid on;
scatter(allOTM.chi, allOTM.Ihat.^2, 16, 'k', 'filled', 'MarkerFaceAlpha', 0.45, ...
    'DisplayName', 'Market OTM quotes');
chiR = linspace(1, tailGuess.maxChiRight, 50);
chiL = linspace(-tailGuess.maxChiLeft, -1, 50);
plot(chiR, tailGuess.withIntercept.cPlus  + tailGuess.withIntercept.betaPlus  * abs(chiR), ...
    'r-', 'LineWidth', 1.8, 'DisplayName', 'OLS w/ intercept');
plot(chiL, tailGuess.withIntercept.cMinus + tailGuess.withIntercept.betaMinus * abs(chiL), ...
    'r-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
plot(chiR, tailGuess.noIntercept.betaPlus  * abs(chiR), 'b--', 'LineWidth', 1.6, ...
    'DisplayName', 'OLS no intercept');
plot(chiL, tailGuess.noIntercept.betaMinus * abs(chiL), 'b--', 'LineWidth', 1.6, ...
    'HandleVisibility', 'off');
xlabel('$\chi = x / (\sigma_t^{\mathrm{ATM}}\sqrt{t})$', 'Interpreter', 'latex');
ylabel('$\hat{I}(\chi)^2$', 'Interpreter', 'latex');
title('Tail Regression on $|\chi| \ge 1$', 'Interpreter', 'latex');
legend('Location', 'best');

subplot(1, 3, 2); hold on; grid on;
maskTail = abs(allOTM.chi) >= 1;
scatter(allOTM.chi(maskTail), (allOTM.Ihat(maskTail).^2) ./ abs(allOTM.chi(maskTail)), ...
    16, 'k', 'filled', 'MarkerFaceAlpha', 0.5, 'DisplayName', '$\hat{I}^2 / |\chi|$ (market)');
yline(tailGuess.withIntercept.betaPlus,  'r-',  'LineWidth', 1.4, 'DisplayName', '$\beta^+$ (w/ int)');
yline(tailGuess.withIntercept.betaMinus, 'b--', 'LineWidth', 1.4, 'DisplayName', '$\beta^-$ (w/ int)');
xlabel('$\chi$', 'Interpreter', 'latex');
ylabel('$\hat{I}(\chi)^2 / |\chi|$', 'Interpreter', 'latex');
title('Asymptotic Regime Check');
legend('Location', 'best', 'Interpreter', 'latex');

subplot(1, 3, 3); hold on; grid on;
maskATM = abs(allOTM.chi) <= 0.75;
scatter(allOTM.chi(maskATM), allOTM.Ihat(maskATM), 18, 'k', 'filled', 'MarkerFaceAlpha', 0.5, ...
    'DisplayName', 'Market (|\chi| \leq 0.75)');
chiATM = linspace(-0.75, 0.75, 100);
plot(chiATM, 1 + atmGuess.skew * chiATM + 0.5 * atmGuess.curvature * chiATM.^2, ...
    'm-', 'LineWidth', 1.8, 'DisplayName', 'Quadratic fit (ATM)');
plot(chiATM, additive_implied_vol(chiATM, atmGuess.eta, atmGuess.k, alpha, 'chi'), ...
    'b--', 'LineWidth', 1.5, 'DisplayName', 'Model at ATM guess');
xlabel('$\chi$', 'Interpreter', 'latex');
ylabel('$\hat{I}(\chi)$', 'Interpreter', 'latex');
title('ATM Expansion Fit (Prop. 2.8)');
legend('Location', 'best');

save_project_figure(fig5, 'fig_v_initial_guesses.png');
end
