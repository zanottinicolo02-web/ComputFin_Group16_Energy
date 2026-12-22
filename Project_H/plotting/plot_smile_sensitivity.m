function plot_smile_sensitivity(t_v, eta_v, k_v, alpha)
% PLOT_SMILE_SENSITIVITY Plot Point iii normal implied volatility sensitivity
%   to sigma_t (level), eta (skew), and k (convexity).
%
%   plot_smile_sensitivity(t_v, eta_v, k_v, alpha)

yPlot = linspace(-3, 3, 121)';
fig3 = figure('Name', 'Point iii: Smile Parameter Sensitivity', 'Position', [80 80 1200 380]);

subplot(1, 3, 1); hold on; grid on;
for sVal = [10, 15, 20]
    xP = yPlot * sVal * sqrt(t_v);
    I_y = additive_implied_vol(yPlot, eta_v, k_v, alpha, 'y');
    plot(xP, sVal * I_y, 'LineWidth', 1.5, 'DisplayName', sprintf('\\sigma_t = %g', sVal));
end
xlabel('x = K - F_0 [USD]');
ylabel('$\mathcal{I}_t(x)$ [USD/$\sqrt{\mathrm{yr}}$]', 'Interpreter', 'latex');
title('\sigma_t Controls Level');
legend('Location', 'best');

subplot(1, 3, 2); hold on; grid on;
for eVal = [-1.0, 0.0, 1.0]
    I_y = additive_implied_vol(yPlot, eVal, 0.8, alpha, 'y');
    plot(yPlot, I_y, 'LineWidth', 1.5, 'DisplayName', sprintf('\\eta = %+.1f', eVal));
end
xlabel('y = x / (\sigma_t \surd t)');
ylabel('I(y)');
title('\eta Controls Skew (Symmetry)');
legend('Location', 'best');

subplot(1, 3, 3); hold on; grid on;
for kVal = [0.05, 0.5, 1.5, 3.0]
    I_y = additive_implied_vol(yPlot, 0.0, kVal, alpha, 'y');
    plot(yPlot, I_y, 'LineWidth', 1.5, 'DisplayName', sprintf('k = %.2f', kVal));
end
xlabel('y = x / (\sigma_t \surd t)');
ylabel('I(y)');
title('k Controls Convexity (Vol-of-Vol)');
legend('Location', 'best');

save_project_figure(fig3, 'fig_iii_smile_sensitivity.png');
end
