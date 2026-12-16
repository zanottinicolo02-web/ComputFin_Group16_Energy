function print_table_separator(titleStr)
% PRINT_TABLE_SEPARATOR Print a clean section banner to the command window.

lineStr = repmat('=', 1, 76);
fprintf('\n%s\n  %s\n%s\n', lineStr, titleStr, lineStr);
end
