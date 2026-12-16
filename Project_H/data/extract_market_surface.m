function surf = extract_market_surface(wtiData, valueDate, opts)
% EXTRACT_MARKET_SURFACE Cascade calibration steps 1-2 for a given value date.
%
%   surf = extract_market_surface(wtiData, valueDate, opts)
%
%   Performs:
%     Step 1: Linear regression of (Call - Put) on Strike (Azzone & Baviera 2021)
%             to obtain synthetic forward F0, discount factor B0, and implied
%             continuously compounded rate r = -ln(B0)/t (ACT/365).
%     Step 2: Bachelier implied volatilities on all OTM options and extraction
%             of ATM normal volatility term structure sigma_t^ATM.
%
%   Inputs:
%     wtiData   - Struct returned by load_wti_data()
%     valueDate - Valuation date (datetime or 'yyyy-MM-dd' string)
%     opts      - Optional struct:
%                   effr            : reference Fed Funds rate (default 0.0005 = 5 bps)
%                   excludeFirst    : 'always' (default for Apr 29), 'spread20bp', or 'none'
%                   spreadThreshBps : threshold in bps for 'spread20bp' (default 20)
%                   maxAbsMoneyness : |x| filter for calibOTM (default 30 USD)
%
%   Output:
%     surf      - Struct with fields:
%                   valueDate, allExpiries (table), calibExpiries (table),
%                   excludedFirst (logical), allOTM (table, calibrated expiries),
%                   calibOTM (table, calibrated expiries & |x| <= maxAbsMoneyness),
%                   expiriesDetail (struct array with per-expiry OTM tables)

if nargin < 3 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'effr') || isempty(opts.effr)
    opts.effr = 0.0005; % ~0.05% EFFR in April 2020
end
if ~isfield(opts, 'excludeFirst') || isempty(opts.excludeFirst)
    opts.excludeFirst = 'always';
end
if ~isfield(opts, 'spreadThreshBps') || isempty(opts.spreadThreshBps)
    opts.spreadThreshBps = 20.0;
end
if ~isfield(opts, 'maxAbsMoneyness') || isempty(opts.maxAbsMoneyness)
    opts.maxAbsMoneyness = 30.0;
end

valueDate = datetime(valueDate);
optDay = wtiData.options(wtiData.options.SETTLEDATE == valueDate, :);
if isempty(optDay)
    error('extract_market_surface:NoData', ...
        'No option quotes found on %s.', datestr(valueDate, 'yyyy-mm-dd'));
end

% Iterate over expiries in chronological order from Expiries sheet
expMeta = wtiData.expiries;
[~, sortIdx] = sort(expMeta.OPTION_EXPIRY);
expMeta = expMeta(sortIdx, :);

details = [];
rowList = {};

for i = 1:height(expMeta)
    code = expMeta.CODE(i);
    expDate = expMeta.OPTION_EXPIRY(i);
    t = days(expDate - valueDate) / 365.0; % ACT/365
    if t <= 0
        continue;
    end

    sub = optDay(optDay.CODE == code, :);
    if isempty(sub)
        continue;
    end

    calls = sub(sub.PUTCALLIND == "C", :);
    puts  = sub(sub.PUTCALLIND == "P", :);

    % Match call-put pairs on identical strikes
    [commonK, iC, iP] = intersect(calls.STRIKE_PRC, puts.STRIKE_PRC);
    nPairs = numel(commonK);
    if nPairs < 2
        continue;
    end

    G = calls.SETTLE(iC) - puts.SETTLE(iP);
    K = commonK;

    % OLS regression: G_i = B0*F0 - B0*K_i + eps_i  (Azzone & Baviera 2021, Eq. 4-5)
    Kbar = mean(K);
    Gbar = mean(G);
    Sxx  = sum((K - Kbar).^2);
    if Sxx <= 0
        continue;
    end
    B0 = -sum((K - Kbar) .* (G - Gbar)) / Sxx;
    if B0 <= 0
        continue;
    end
    F0 = Gbar / B0 + Kbar;

    Ghat = B0 * (F0 - K);
    ssRes = sum((G - Ghat).^2);
    ssTot = sum((G - Gbar).^2);
    R2 = 1 - ssRes / max(ssTot, eps);

    rImplied = -log(B0) / t;
    spreadBps = (rImplied - opts.effr) * 1e4;

    % Select OTM options: Calls for K >= F0, Puts for K < F0
    otmC = calls(calls.STRIKE_PRC >= F0, :);
    otmP = puts(puts.STRIKE_PRC < F0, :);
    otm  = [otmP; otmC];
    [~, ord] = sort(otm.STRIKE_PRC);
    otm = otm(ord, :);

    x = otm.STRIKE_PRC - F0;
    iv = bachelier_implied_vol(otm.SETTLE, x, t, B0, otm.PUTCALLIND);

    % Keep valid invertible OTM quotes (positive time value -> finite IV > 0)
    validIV = ~isnan(iv) & (iv > 0);
    otm = otm(validIV, :);
    x   = x(validIV);
    iv  = iv(validIV);

    if isempty(otm)
        continue;
    end

    % Extract ATM normal volatility sigma_t^ATM by interpolating IV to x = 0
    sigmaATM = extract_atm_vol(x, iv);
    if isnan(sigmaATM) || sigmaATM <= 0
        continue;
    end

    chi  = x / (sigmaATM * sqrt(t));
    Ihat = iv / sigmaATM;

    otmTbl = table( ...
        repmat(code, numel(x), 1), ...
        repmat(expDate, numel(x), 1), ...
        repmat(t, numel(x), 1), ...
        repmat(F0, numel(x), 1), ...
        repmat(B0, numel(x), 1), ...
        repmat(sigmaATM, numel(x), 1), ...
        otm.STRIKE_PRC, ...
        otm.PUTCALLIND, ...
        otm.SETTLE, ...
        x, ...
        iv, ...
        chi, ...
        Ihat, ...
        'VariableNames', {'CODE','EXPIR_DATE','t','F0','B0','sigmaATM', ...
                          'STRIKE','PUTCALLIND','PRICE','x','IV','chi','Ihat'} ...
    );

    nOTM30 = sum(abs(x) <= opts.maxAbsMoneyness);

    d = struct( ...
        'code', code, ...
        'underlying', expMeta.UNDERLYING(i), ...
        'deliveryMonth', expMeta.DELIVERY_MONTH(i), ...
        'expirDate', expDate, ...
        'futuresLastTrade', expMeta.FUTURES_LAST_TRADE(i), ...
        't', t, ...
        'nPairs', nPairs, ...
        'F0', F0, ...
        'B0', B0, ...
        'rImplied', rImplied, ...
        'spreadBps', spreadBps, ...
        'R2', R2, ...
        'sigmaATM', sigmaATM, ...
        'totalVarATM', (sigmaATM^2) * t, ...
        'nOTM', height(otmTbl), ...
        'nOTM30', nOTM30, ...
        'otm', otmTbl ...
    );

    if isempty(details)
        details = d;
    else
        details(end+1) = d; %#ok<AGROW>
    end

    rowList(end+1, :) = {code, expMeta.UNDERLYING(i), expDate, t, nPairs, ...
        F0, B0, rImplied, spreadBps, R2, sigmaATM, (sigmaATM^2)*t, height(otmTbl), nOTM30}; %#ok<AGROW>
end

if isempty(details)
    error('extract_market_surface:NoValidExpiries', ...
        'No valid expiries found on %s.', datestr(valueDate, 'yyyy-mm-dd'));
end

allExpiries = cell2table(rowList, 'VariableNames', ...
    {'CODE','UNDERLYING','EXPIR_DATE','t','nPairs','F0','B0','rImplied', ...
     'spreadBps','R2','sigmaATM','totalVarATM','nOTM','nOTM30'});

% Decide whether to exclude the first expiry
excludeFirst = false;
if height(allExpiries) > 1
    switch lower(opts.excludeFirst)
        case 'always'
            excludeFirst = true;
        case 'spread20bp'
            % Paper Section 4.2 rule: exclude front expiry if spread > 20 bps
            excludeFirst = abs(allExpiries.spreadBps(1)) > opts.spreadThreshBps;
        case 'none'
            excludeFirst = false;
        otherwise
            error('extract_market_surface:InvalidRule', ...
                'Unknown excludeFirst rule: %s', opts.excludeFirst);
    end
end

if excludeFirst
    keepIdx = 2:numel(details);
else
    keepIdx = 1:numel(details);
end

calibExpiries = allExpiries(keepIdx, :);
calibDetails  = details(keepIdx);

% Pool all OTM quotes across calibrated expiries
otmCells = arrayfun(@(s) s.otm, calibDetails, 'UniformOutput', false);
allOTM = vertcat(otmCells{:});
calibOTM = allOTM(abs(allOTM.x) <= opts.maxAbsMoneyness, :);

surf = struct( ...
    'valueDate', valueDate, ...
    'effr', opts.effr, ...
    'excludedFirst', excludeFirst, ...
    'allExpiries', allExpiries, ...
    'calibExpiries', calibExpiries, ...
    'allDetails', details, ...
    'calibDetails', calibDetails, ...
    'allOTM', allOTM, ...
    'calibOTM', calibOTM ...
);
end

function sigmaATM = extract_atm_vol(x, iv)
% Linearly interpolate (or extrapolate from the two nearest strikes if
% all OTM strikes lie on one side of F0, e.g. SEP21 on 2020-04-29) to x = 0.
[xU, ia] = unique(x, 'sorted');
ivU = iv(ia);

if numel(xU) == 1
    sigmaATM = ivU(1);
    return;
end

% Exact ATM strike present
exactIdx = find(abs(xU) < 1e-12, 1);
if ~isempty(exactIdx)
    sigmaATM = ivU(exactIdx);
    return;
end

idxNeg = find(xU < 0, 1, 'last');
idxPos = find(xU > 0, 1, 'first');

if ~isempty(idxNeg) && ~isempty(idxPos)
    % Bracketed interpolation between nearest strikes below and above F0
    x1 = xU(idxNeg);  v1 = ivU(idxNeg);
    x2 = xU(idxPos);  v2 = ivU(idxPos);
    sigmaATM = v1 + (0 - x1) * (v2 - v1) / (x2 - x1);
else
    % One-sided: linear extrapolation using the two closest strikes to x = 0
    [~, nearOrd] = sort(abs(xU));
    i1 = nearOrd(1);
    i2 = nearOrd(2);
    x1 = xU(i1); v1 = ivU(i1);
    x2 = xU(i2); v2 = ivU(i2);
    sigmaATM = v1 + (0 - x1) * (v2 - v1) / (x2 - x1);
    if sigmaATM <= 0
        sigmaATM = v1;
    end
end
end
