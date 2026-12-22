function plot_benchmarks(surf, cal_a5, cal_a0, levy_a5, levy_a0, slice_a5, uDecay, absInc_a0, limit_a0, absInc_a5)
% PLOT_BENCHMARKS Plot Point x benchmark comparisons (ATM vol, RMSE, slice-by-slice
%   parameters, smiles, and increment characteristic function decay).
%
%   plot_benchmarks(surf, cal_a5, cal_a0, levy_a5, levy_a0, slice_a5, uDecay, absInc_a0, limit_a0, absInc_a5)

tExp    = surf.calibExpiries.t;
etaStar = cal_a5.eta;
kStar   = cal_a5.k;
nCalExp = numel(surf.calibDetails);

% Plot 1: ATM Vol comparison (cf. Fig. 7) & RMSE per expiry (cf. Fig. 9)
fig10a = figure('Name', 'Point x: Benchmarks ATM Vol & RMSE (cf. Figs. 7 & 9)', 'Position', [80 80 1100 430]);

subplot(1, 2, 1); hold on; grid on;
plot(tExp, surf.calibExpiries.sigmaATM, 'rs-', 'LineWidth', 1.8, 'MarkerSize', 7, 'DisplayName', 'Market ATM vol');
plot(tExp, surf.calibExpiries.sigmaATM, 'bo',  'LineWidth', 1.2, 'MarkerSize', 5, 'DisplayName', 'Additive Bach. (exact)');
plot(tExp, levy_a5.rmsePerExpiry.modelATMVol, 'k--', 'LineWidth', 1.6, 'DisplayName', 'Levy Bachelier (\alpha=1/2)');
plot(tExp, levy_a0.rmsePerExpiry.modelATMVol, 'm:',  'LineWidth', 1.6, 'DisplayName', 'Levy Bachelier (\alpha=0)');
xlabel('Time to maturity t [yr]'); ylabel('ATM Normal Vol [USD/\surd yr]');
title('ATM Volatility Term Structure (cf. Fig. 7)'); legend('Location', 'best');

subplot(1, 2, 2); hold on; grid on;
plot(tExp, cal_a5.rmsePerExpiry.RMSE,  'bo-',  'LineWidth', 1.6, 'MarkerFaceColor', 'b', 'DisplayName', 'Additive Bach. (\alpha=1/2)');
plot(tExp, cal_a0.rmsePerExpiry.RMSE,  'cs--', 'LineWidth', 1.4, 'DisplayName', 'Additive Bach. (\alpha=0)');
plot(tExp, slice_a5.slices.RMSE,       'g^-.', 'LineWidth', 1.5, 'DisplayName', 'Slice-by-Slice (\alpha=1/2)');
plot(tExp, levy_a5.rmsePerExpiry.RMSE, 'k--',  'LineWidth', 1.6, 'DisplayName', 'Levy Bachelier (\alpha=1/2)');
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

% Plot 3: Model smiles comparison across all calibrated expiries (cf. Fig. 8)
fig10c = figure('Name', 'Point x: Benchmark Smiles (cf. Fig. 8)', 'Position', [40 40 1300 700]);
for i = 1:nCalExp
    det = surf.calibDetails(i);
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

% Plot 4: Increment CF decay (alpha = 0 atom vs alpha = 1/2 exponential decay)
fig10d = figure('Name', 'Point x: Increment CF Decay (alpha=0 vs alpha=1/2)', 'Position', [80 80 720 420]);
semilogx(uDecay, absInc_a0, 'r-', 'LineWidth', 1.8, 'DisplayName', '\alpha = 0 (VG): |\phi_{t_{j+1}}(u)/\phi_{t_j}(u)|'); hold on;
yline(limit_a0, 'r--', 'LineWidth', 1.3, 'DisplayName', sprintf('Asymptotic limit (V_1/V_2)^{1/k} = %.4f', limit_a0));
semilogx(uDecay, absInc_a5, 'b-', 'LineWidth', 1.8, 'DisplayName', '\alpha = 1/2 (NIG): |\phi_{t_{j+1}}(u)/\phi_{t_j}(u)|');
grid on; xlabel('|u|'); ylabel('|\phi_{t_{j+1}}(u) / \phi_{t_j}(u)|');
title('Increment Characteristic Function Decay: \alpha = 0 (Atom) vs \alpha = 1/2');
legend('Location', 'best');
save_project_figure(fig10d, 'fig_x_alpha0_cf_decay.png');
end
