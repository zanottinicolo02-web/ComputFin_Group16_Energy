function plot_negative_prices(negTbl)
% PLOT_NEGATIVE_PRICES Plot Point ix negative futures probabilities and K=0 put values.
%
%   plot_negative_prices(negTbl)

fig9 = figure('Name', 'Point ix: Negative Price Probabilities & K=0 Put', 'Position', [80 80 1000 400]);

subplot(1, 2, 1);
bar(categorical(negTbl.CODE, negTbl.CODE), [negTbl.ProbNeg_Add_Pct, negTbl.ProbNeg_Bach_Pct]);
grid on;
ylabel('P(F_T < 0) [%]');
title('Probability of Negative Futures at Expiry');
legend({'Additive Bachelier', 'Bachelier (ATM vol)'}, 'Location', 'best');

subplot(1, 2, 2);
bar(categorical(negTbl.CODE, negTbl.CODE), [negTbl.Put0_Add_USD, negTbl.Put0_Bach_USD]);
grid on;
ylabel('Put Price at K = 0 [USD]');
title('Zero-Strike Put Option Value');
legend({'Additive Bachelier', 'Bachelier (ATM vol)'}, 'Location', 'best');

save_project_figure(fig9, 'fig_ix_negative_prices.png');
end
