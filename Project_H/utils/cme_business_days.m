function dates = cme_business_days(startDate, endDate)
% CME_BUSINESS_DAYS Generate CME WTI crude oil business days in [startDate, endDate].
%
%   dates = cme_business_days(startDate, endDate)
%
%   Returns all weekdays (Mon-Fri) between startDate and endDate inclusive,
%   excluding official CME NYMEX crude oil full-closure holidays in 2020:
%     New Year's Day (Jan 1), MLK Day (Jan 20), Presidents' Day (Feb 17),
%     Good Friday (Apr 10), Memorial Day (May 25), Independence Day (Jul 3),
%     Labor Day (Sep 7), Thanksgiving Day (Nov 26), Christmas Day (Dec 25).
%   Note: CME WTI crude oil trades and settles normally on Columbus Day
%   (Oct 12, 2020) and Veterans Day (Nov 11, 2020).

startDate = datetime(startDate);
endDate   = datetime(endDate);

allDates = (startDate:caldays(1):endDate)';
wd = weekday(allDates); % 1=Sun, 7=Sat
isWeekday = (wd >= 2) & (wd <= 6);

cmeHolidays2020 = datetime([ ...
    2020,  1,  1; ... % New Year's Day
    2020,  1, 20; ... % MLK Day
    2020,  2, 17; ... % Presidents' Day
    2020,  4, 10; ... % Good Friday
    2020,  5, 25; ... % Memorial Day
    2020,  7,  3; ... % Independence Day (observed)
    2020,  9,  7; ... % Labor Day
    2020, 11, 26; ... % Thanksgiving Day
    2020, 12, 25  ... % Christmas Day
]);

isHol = ismember(allDates, cmeHolidays2020);
dates = allDates(isWeekday & ~isHol);
end
