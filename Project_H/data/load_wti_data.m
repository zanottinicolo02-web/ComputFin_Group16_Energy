function data = load_wti_data(xlsxPath, forceReload)
% LOAD_WTI_DATA Load WTI options dataset from DATA_WTI.xlsx with MAT caching.
%
%   data = load_wti_data(xlsxPath, forceReload)
%
%   Reads the 'Info', 'Expiries', and 'Options' sheets of DATA_WTI.xlsx.
%   To avoid repeatedly parsing the 160,000-row Excel workbook, the parsed
%   struct is cached in data/DATA_WTI_cache.mat and automatically refreshed
%   if DATA_WTI.xlsx has a newer modification timestamp.

rootDir = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(xlsxPath)
    xlsxPath = fullfile(rootDir, 'DATA_WTI.xlsx');
end
if nargin < 2 || isempty(forceReload)
    forceReload = false;
end

cachePath = fullfile(rootDir, 'data', 'DATA_WTI_cache.mat');
xlsxInfo = dir(xlsxPath);
if isempty(xlsxInfo)
    error('load_wti_data:FileNotFound', 'Cannot find Excel file: %s', xlsxPath);
end

if ~forceReload && isfile(cachePath)
    cacheInfo = dir(cachePath);
    if cacheInfo.datenum >= xlsxInfo.datenum
        S = load(cachePath, 'data');
        data = S.data;
        return;
    end
end

fprintf('Reading %s (first run may take ~15s; caching to MAT file)...\n', xlsxPath);
tStart = tic;

infoTbl = readtable(xlsxPath, 'Sheet', 'Info', 'TextType', 'string');
expTbl  = readtable(xlsxPath, 'Sheet', 'Expiries', 'TextType', 'string');
optTbl  = readtable(xlsxPath, 'Sheet', 'Options', 'TextType', 'string');

% Normalize column types cleanly
expTbl.CODE               = string(expTbl.CODE);
expTbl.UNDERLYING         = string(expTbl.UNDERLYING);
expTbl.DELIVERY_MONTH     = string(expTbl.DELIVERY_MONTH);
expTbl.OPTION_EXPIRY      = datetime(expTbl.OPTION_EXPIRY);
expTbl.FUTURES_LAST_TRADE = datetime(expTbl.FUTURES_LAST_TRADE);

optTbl.SETTLEDATE = datetime(optTbl.SETTLEDATE);
optTbl.CODE       = string(optTbl.CODE);
optTbl.UNDERLYING = string(optTbl.UNDERLYING);
optTbl.EXPIR_DATE = datetime(optTbl.EXPIR_DATE);
optTbl.STRIKE_PRC = double(optTbl.STRIKE_PRC);
optTbl.PUTCALLIND = upper(string(optTbl.PUTCALLIND));
optTbl.SETTLE     = double(optTbl.SETTLE);

% Remove any rows with missing or non-positive settlement prices
valid = ~isnat(optTbl.SETTLEDATE) & ~isnat(optTbl.EXPIR_DATE) & ...
        ~isnan(optTbl.STRIKE_PRC) & ~isnan(optTbl.SETTLE) & (optTbl.SETTLE > 0);
optTbl = optTbl(valid, :);

data = struct( ...
    'info', infoTbl, ...
    'expiries', expTbl, ...
    'options', optTbl, ...
    'valueDates', unique(optTbl.SETTLEDATE) ...
);

save(cachePath, 'data', '-v7.3');
fprintf('Loaded %d option rows across %d dates in %.2f s (cached).\n', ...
    height(optTbl), numel(data.valueDates), toc(tStart));
end
