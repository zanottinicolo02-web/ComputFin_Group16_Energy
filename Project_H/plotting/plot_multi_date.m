function plot_multi_date(dTbl, expJun20, expSep20)
% PLOT_MULTI_DATE Plot Point xii multi-date implied rate spreads, parameter
%   evolution (eta, k), and 1-day parameter stability (DeltaRMSE).
%
%   plot_multi_date(dTbl, expJun20, expSep20)

% Plot 1: Spread of option-implied rates over EFFR (cf. Fig. 1)
fig12a = figure('Name', 'Point xii: Implied Rate Spreads (cf. Fig. 1)', 'Position', [80 80 900 420]);
yyaxis left;
plot(dTbl.Date, dTbl.SpreadFirstBps, 'b.-', 'LineWidth', 1.3, 'DisplayName', 'First expiry spread [bps]');
ylabel('First expiry spread over EFFR [bps]');
yyaxis right;
plot(dTbl.Date, dTbl.SpreadRestBps, 'gs--', 'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Avg remaining expiries [bps]');
ylabel('Average remaining expiries spread [bps]');
xline(expJun20, 'k:', 'JUN20 exp', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(expSep20, 'k:', 'SEP20 exp', 'LineWidth', 1.2, 'HandleVisibility', 'off');
grid on; xlabel('Value Date');
title('Option-Implied Discount Rate Spread over EFFR (cf. Fig. 1)');
legend('Location', 'north');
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
end
