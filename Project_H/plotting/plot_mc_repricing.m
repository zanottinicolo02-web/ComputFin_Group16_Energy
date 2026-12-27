function plot_mc_repricing(expiryTimes, totalVarExp, monTimes, VMon, xGrid, exactPrices, mcPrices, mcSE, zCrit95, inCI)
% PLOT_MC_REPRICING Plot Point vii linearly interpolated total variance and
%   DEC20 European OTM MC repricing error check.
%
%   plot_mc_repricing(expiryTimes, totalVarExp, monTimes, VMon, xGrid, exactPrices, mcPrices, mcSE, zCrit95, inCI)

fig7 = figure('Name', 'Point vii: Total Variance & DEC20 MC Repricing Error', 'Position', [80 80 1050 420]);

subplot(1, 2, 1); hold on; grid on;
plot([0; expiryTimes(:)], [0; totalVarExp(:)], 'b-', 'LineWidth', 1.6, ...
    'DisplayName', 'Linear interpolation of \sigma_s^2 s');
plot(expiryTimes, totalVarExp, 'bo', 'MarkerSize', 6, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Calibrated option expiries');
plot(monTimes, VMon, 'r.', 'MarkerSize', 10, ...
    'DisplayName', sprintf('DEC20 MC grid (%d dates)', numel(monTimes)));
xlabel('Time s [yr]');
ylabel('Total Variance \sigma_s^2 s [USD^2]');
title('Interpolated Total Variance (Strictly Increasing)');
legend('Location', 'southeast');

subplot(1, 2, 2); hold on; grid on;
plot(xGrid, mcPrices - exactPrices, 'b.-', 'LineWidth', 1.2, 'DisplayName', 'MC - Exact');
plot(xGrid,  zCrit95 * mcSE, 'r--', 'LineWidth', 1.2, 'DisplayName', '\pm 95% CI band');
plot(xGrid, -zCrit95 * mcSE, 'r--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(0, 'k:', 'HandleVisibility', 'off');
xlabel('Moneyness x = K - F_0 [USD]');
ylabel('MC - Exact [USD]');
title(sprintf('DEC20 Pricing Error & 95%% CI (Coverage: %.1f%%)', 100 * mean(inCI)));
legend('Location', 'best');

save_project_figure(fig7, 'fig_vii_mc_repricing_dec20.png');
end
