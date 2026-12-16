function res = calibrate_multi_date(wtiData, startDate, endDate, alpha, opts)
% CALIBRATE_MULTI_DATE Daily cascade calibration over [startDate, endDate] (Point xii).
%
%   res = calibrate_multi_date(wtiData, startDate, endDate, alpha, opts)
%
%   Repeats the cascade calibration on every business date from startDate
%   (default 2020-04-23) to endDate (default 2020-08-31), when CME used the
%   Bachelier model (Section 4.2 of Baviera & Massaria 2026).
%   Measures parameter stability via:
%     DeltaRMSE(t0) = RMSE_{t0}(eta_{t0-1}, k_{t0-1}) - RMSE_{t0}(eta_{t0}, k_{t0})
%   and records front-expiry vs remaining-expiries implied rate spreads over EFFR.

if nargin < 2 || isempty(startDate)
    startDate = datetime(2020, 4, 23);
else
    startDate = datetime(startDate);
end
if nargin < 3 || isempty(endDate)
    endDate = datetime(2020, 8, 31);
else
    endDate = datetime(endDate);
end
if nargin < 4 || isempty(alpha)
    alpha = 0.5;
end
if nargin < 5 || isempty(opts)
    opts = struct();
end

allDates = wtiData.valueDates;
dates = allDates(allDates >= startDate & allDates <= endDate);
nDates = numel(dates);

etaArr         = nan(nDates, 1);
kArr           = nan(nDates, 1);
I0Arr          = nan(nDates, 1);
rmseOpt        = nan(nDates, 1);
rmsePrevDay    = nan(nDates, 1);
deltaRMSE      = nan(nDates, 1);
spreadFirstBps = nan(nDates, 1);
spreadRestBps  = nan(nDates, 1);
excludedFirst  = false(nDates, 1);
nCalibOTM      = zeros(nDates, 1);
nCalibExp      = zeros(nDates, 1);
firstCode      = strings(nDates, 1);

surfOpts = struct('effr', 0.0005, 'excludeFirst', 'spread20bp', ...
                  'spreadThreshBps', 20.0, 'maxAbsMoneyness', 30.0);
calOpts = struct('fftOpts', struct('M', 12)); % Fast & ~1e-11 accurate for daily loop

tStart = tic;
etaPrev = -0.5;
kPrev   = 0.8;

for d = 1:nDates
    valDate = dates(d);
    surf = extract_market_surface(wtiData, valDate, surfOpts);

    firstCode(d)      = surf.allExpiries.CODE(1);
    spreadFirstBps(d) = surf.allExpiries.spreadBps(1);
    if height(surf.allExpiries) > 1
        spreadRestBps(d) = mean(surf.allExpiries.spreadBps(2:end));
    end
    excludedFirst(d) = surf.excludedFirst;
    nCalibOTM(d)     = height(surf.calibOTM);
    nCalibExp(d)     = height(surf.calibExpiries);

    % On first day, get initial guess from ATM expansion; subsequently warm-start
    if d == 1
        try
            atmG = initial_guess_atm(surf.allOTM, alpha, 0.75);
            if isfinite(atmG.eta) && isfinite(atmG.k) && atmG.k > 0
                eta0 = atmG.eta;
                k0   = atmG.k;
            else
                eta0 = etaPrev; k0 = kPrev;
            end
        catch
            eta0 = etaPrev; k0 = kPrev;
        end
    else
        eta0 = etaPrev;
        k0   = kPrev;
    end

    cRes = calibrate_cascade(surf.calibOTM, eta0, k0, alpha, calOpts);
    etaArr(d)  = cRes.eta;
    kArr(d)    = cRes.k;
    I0Arr(d)   = cRes.I0;
    rmseOpt(d) = cRes.rmseFinal;

    if d > 1
        [~, rmsePrevDay(d)] = calibration_objective(etaPrev, kPrev, surf.calibOTM, alpha, calOpts.fftOpts);
        deltaRMSE(d) = rmsePrevDay(d) - rmseOpt(d);
    end

    etaPrev = cRes.eta;
    kPrev   = cRes.k;
end
elapsed = toc(tStart);

dailyTbl = table( ...
    dates, firstCode, excludedFirst, nCalibExp, nCalibOTM, ...
    spreadFirstBps, spreadRestBps, etaArr, kArr, I0Arr, ...
    rmseOpt, rmsePrevDay, deltaRMSE, ...
    'VariableNames', {'Date','FirstExpiry','ExcludedFirst','nExp','nOTM', ...
                      'SpreadFirstBps','SpreadRestBps','eta','k','I0', ...
                      'RMSE_Opt','RMSE_PrevDay','DeltaRMSE'} ...
);

res = struct( ...
    'daily', dailyTbl, ...
    'elapsedTime', elapsed, ...
    'meanDeltaRMSE', mean(deltaRMSE(2:end), 'omitnan'), ...
    'medianDeltaRMSE', median(deltaRMSE(2:end), 'omitnan'), ...
    'maxDeltaRMSE', max(deltaRMSE(2:end), [], 'omitnan'), ...
    'p95DeltaRMSE', prctile_base(deltaRMSE(2:end), 95) ...
);
end

function q = prctile_base(x, p)
% Base-MATLAB percentile (no Statistics Toolbox dependency)
x = sort(x(~isnan(x)));
if isempty(x)
    q = NaN;
    return;
end
n = numel(x);
idx = 1 + (p / 100) * (n - 1);
lo = floor(idx);
hi = ceil(idx);
if lo == hi
    q = x(lo);
else
    q = x(lo) + (idx - lo) * (x(hi) - x(lo));
end
end
