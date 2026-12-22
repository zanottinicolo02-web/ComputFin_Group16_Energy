function plot_lewis_validation(xGrid, errAbs, kLimitVals, maxDiffBach)
% PLOT_LEWIS_VALIDATION Plot Point ii Bachelier-Lewis FFT validation diagnostics.
%
%   plot_lewis_validation(xGrid, errAbs, kLimitVals, maxDiffBach)

fig2 = figure('Name', 'Point ii: Bachelier-Lewis Validation', 'Position', [80 80 1050 420]);

subplot(1, 2, 1);
semilogy(xGrid, max(errAbs, 1e-16), 'b-', 'LineWidth', 1.4);
grid on;
xlabel('Moneyness x = K - F_0 [USD]');
ylabel('|C_{FFT} - C_{real}| [USD]');
title('Bachelier-Lewis FFT vs Real-Space (Eq. 9)');

subplot(1, 2, 2);
loglog(kLimitVals, maxDiffBach, 'ro-', 'LineWidth', 1.5, 'MarkerFaceColor', 'r');
grid on;
xlabel('k');
ylabel('max_x |C_{FFT}(x; k) - C_b(x)| [USD]');
title('Convergence to Bachelier Formula as k \rightarrow 0^+');

save_project_figure(fig2, 'fig_ii_lewis_validation.png');
end
