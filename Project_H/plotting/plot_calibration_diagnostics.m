function plot_calibration_diagnostics(surf, calRes, starts, alpha)
% PLOT_CALIBRATION_DIAGNOSTICS Plot Point vi objective landscape, RMSE per expiry,
%   and model vs market normal implied volatility smiles.
%
%   plot_calibration_diagnostics(surf, calRes, starts, alpha)

etaStar = calRes.eta;
kStar   = calRes.k;
nStarts = size(starts, 1);

% Plot 1: Objective function (RMSE) in the (eta, ln k) plane
etaGrid = linspace(etaStar - 1.5, etaStar + 1.5, 45);
lnkGrid = linspace(log(kStar) - 1.8, log(kStar) + 1.8, 45);
[EE, LL] = meshgrid(etaGrid, lnkGrid);
Z_rmse = zeros(size(EE));
fastFFT = struct('M', 11);
for i = 1:numel(EE)
    [~, Z_rmse(i)] = calibration_objective(EE(i), exp(LL(i)), surf.calibOTM, alpha, fastFFT);
end

fig6a = figure('Name', 'Point vi: Objective Function in (eta, ln k) Plane', 'Position', [80 80 760 540]);
contourf(EE, LL, log10(Z_rmse), 28, 'LineColor', 'none', 'HandleVisibility', 'off'); colorbar; hold on;
contour(EE, LL, Z_rmse, [calRes.rmseFinal*1.05, calRes.rmseFinal*1.2, calRes.rmseFinal*1.5, ...
    calRes.rmseFinal*2, calRes.rmseFinal*3], 'w-', 'LineWidth', 0.9, 'ShowText', 'on', 'HandleVisibility', 'off');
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
plot(calRes.rmsePerExpiry.t, calRes.rmsePerExpiry.RMSE, 'bo-', 'LineWidth', 1.6, 'MarkerFaceColor', 'b');
grid on; xlabel('Time to maturity t [yr]'); ylabel('RMSE [USD]');
title('Additive Bachelier Calibration RMSE per Expiry (29 April 2020, cf. Fig. 9)');
text(calRes.rmsePerExpiry.t, calRes.rmsePerExpiry.RMSE + 0.005, calRes.rmsePerExpiry.CODE, ...
    'HorizontalAlignment', 'center', 'FontSize', 8);
save_project_figure(fig6b, 'fig_vi_rmse_per_expiry.png');

% Plot 3: Model vs Market Smiles for all calibrated expiries (cf. Fig. 8)
fig6c = figure('Name', 'Point vi: Model vs Market Smiles (cf. Fig. 8)', 'Position', [40 40 1300 700]);
nCalExp = numel(surf.calibDetails);
for i = 1:nCalExp
    det = surf.calibDetails(i);
    otm30 = det.otm(abs(det.otm.x) <= 30, :);
    xLine = linspace(min(otm30.x), max(otm30.x), 80)';
    chiLine = xLine / (det.sigmaATM * sqrt(det.t));
    ivMod = det.sigmaATM * additive_implied_vol(chiLine, etaStar, kStar, alpha, 'chi');

    subplot(2, 4, i); hold on; grid on;
    plot(otm30.x, otm30.IV, 'r-', 'LineWidth', 1.6, 'DisplayName', 'Market');
    plot(xLine, ivMod, 'b.', 'MarkerSize', 9, 'DisplayName', 'Additive Bach.');
    xlim([-30, 30]);
    xlabel('x [USD]'); ylabel('$\mathcal{I}_t(x)$', 'Interpreter', 'latex');
    title(sprintf('%s (t=%.2f yr, RMSE=%.3f)', det.code, det.t, calRes.rmsePerExpiry.RMSE(i)));
    if i == 1
        legend('Location', 'best');
    end
end
sgtitle('Model vs Market Normal Implied Volatility Smiles (29 April 2020, cf. Fig. 8)');
save_project_figure(fig6c, 'fig_vi_model_vs_market_smiles.png');
end
