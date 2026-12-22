function plot_mc_repricing(xGrid, exactPrices, mcPrices, mcSE, zCrit95, inCI)
% PLOT_MC_REPRICING Plot Point vii DEC20 European OTM MC repricing check.
%
%   plot_mc_repricing(xGrid, exactPrices, mcPrices, mcSE, zCrit95, inCI)

fig7 = figure('Name', 'Point vii: DEC20 MC Repricing Check', 'Position', [80 80 1050 420]);

subplot(1, 2, 1); hold on; grid on;
plot(xGrid, exactPrices, 'b-', 'LineWidth', 1.6, 'DisplayName', 'Exact (Bachelier-Lewis FFT)');
errorbar(xGrid(1:3:end), mcPrices(1:3:end), zCrit95 * mcSE(1:3:end), 'ro', ...
    'MarkerSize', 4, 'DisplayName', 'MC (95% CI, every 3rd strike)');
xlabel('Moneyness x = K - F_0 [USD]');
ylabel('OTM Option Price [USD]');
title('DEC20 European OTM Options: Exact vs Fast MC');
legend('Location', 'best');

subplot(1, 2, 2); hold on; grid on;
plot(xGrid, mcPrices - exactPrices, 'b.-', 'LineWidth', 1.2, 'DisplayName', 'MC - Exact');
plot(xGrid,  zCrit95 * mcSE, 'r--', 'LineWidth', 1.2, 'DisplayName', '\pm 95% CI band');
plot(xGrid, -zCrit95 * mcSE, 'r--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(0, 'k:');
xlabel('Moneyness x = K - F_0 [USD]');
ylabel('MC - Exact [USD]');
title(sprintf('Pricing Error & 95%% CI (Coverage: %.1f%%)', 100 * mean(inCI)));
legend('Location', 'best');

save_project_figure(fig7, 'fig_vii_mc_repricing_dec20.png');
end
