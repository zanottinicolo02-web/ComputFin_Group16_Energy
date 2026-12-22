function plot_rates_and_atm(surf, effr)
% PLOT_RATES_AND_ATM Plot Point iv option-implied discount rates and ATM term structure.
%
%   plot_rates_and_atm(surf, effr)

totVarCalib = surf.calibExpiries.totalVarATM;

fig4 = figure('Name', 'Point iv: Option-Implied Rates & ATM Term Structure', 'Position', [80 80 1200 380]);

subplot(1, 3, 1); hold on; grid on;
plot(surf.allExpiries.t, surf.allExpiries.rImplied * 100, 'gs--', 'LineWidth', 1.5, ...
    'MarkerFaceColor', 'g', 'DisplayName', 'Option-implied rate');
yline(effr * 100, 'b-', 'LineWidth', 1.5, 'DisplayName', 'EFFR (~0.05%)');
xlabel('Time to maturity t [yr]');
ylabel('Continuously compounded rate [%]');
title('Option-Implied Rates vs EFFR (cf. Fig. 6)');
legend('Location', 'best');

subplot(1, 3, 2); hold on; grid on;
plot(surf.allExpiries.t, surf.allExpiries.sigmaATM, 'ro-', 'LineWidth', 1.5, ...
    'MarkerFaceColor', 'r', 'DisplayName', 'All expiries');
plot(surf.calibExpiries.t, surf.calibExpiries.sigmaATM, 'bs-', 'LineWidth', 1.5, ...
    'MarkerFaceColor', 'b', 'DisplayName', 'Calibrated (excl. JUN20)');
xlabel('Time to maturity t [yr]');
ylabel('\sigma_t^{ATM} [USD/\surd yr]');
title('ATM Normal Volatility Term Structure');
legend('Location', 'best');

subplot(1, 3, 3); hold on; grid on;
plot([0; surf.calibExpiries.t], [0; totVarCalib], 'bo-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
xlabel('Time to maturity t [yr]');
ylabel('(\sigma_t^{ATM})^2 t [USD^2]');
title('ATM Total Variance (Strictly Increasing)');

save_project_figure(fig4, 'fig_iv_rates_and_atm.png');
end
