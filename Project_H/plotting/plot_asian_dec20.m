function plot_asian_dec20(xAsian, asianComp, euroExact, zCrit95)
% PLOT_ASIAN_DEC20 Plot Point viii DEC20 average price call comparison.
%
%   plot_asian_dec20(xAsian, asianComp, euroExact, zCrit95)

fig8 = figure('Name', 'Point viii: DEC20 Average Price Call', 'Position', [80 80 1050 420]);

subplot(1, 2, 1); hold on; grid on;
plot(xAsian, asianComp.MC_CV, 'bo-', 'LineWidth', 1.6, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Additive Bachelier (MC-CV)');
plot(xAsian, asianComp.Bachelier_Closed, 'rs--', 'LineWidth', 1.5, 'MarkerFaceColor', 'r', ...
    'DisplayName', 'Bachelier (time-dep ATM vol)');
plot(xAsian, euroExact, 'k:', 'LineWidth', 1.4, 'DisplayName', 'European Call (Additive Bach.)');
xlabel('Moneyness K - F_0 [USD]');
ylabel('Call Price [USD]');
title('DEC20 Average Price Call vs Bachelier & European');
legend('Location', 'best');

subplot(1, 2, 2); hold on; grid on;
bar(xAsian, asianComp.Diff_Add_vs_Bach, 0.5, 'FaceColor', [0.2 0.45 0.8]);
errorbar(xAsian, asianComp.Diff_Add_vs_Bach, zCrit95 * asianComp.SE_CV, 'k.', 'LineWidth', 1.3);
yline(0, 'k-');
xlabel('Moneyness K - F_0 [USD]');
ylabel('Additive - Bachelier [USD]');
title('Price Difference: Additive Bachelier minus Time-Dep Bachelier');

save_project_figure(fig8, 'fig_viii_asian_dec20.png');
end
