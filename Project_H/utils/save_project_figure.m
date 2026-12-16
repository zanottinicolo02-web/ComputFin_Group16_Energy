function figPath = save_project_figure(figHandle, filename)
% SAVE_PROJECT_FIGURE Save a figure to the project figures/ folder (PNG).
%
%   figPath = save_project_figure(figHandle, filename)

rootDir = fileparts(fileparts(mfilename('fullpath')));
figDir = fullfile(rootDir, 'figures');
if ~isfolder(figDir)
    mkdir(figDir);
end

if ~endsWith(filename, '.png', 'IgnoreCase', true)
    filename = [filename, '.png'];
end
figPath = fullfile(figDir, filename);

% Force crisp light theme for publication-quality figures (MATLAB R2025a+ dark mode safe)
try
    theme(figHandle, 'light');
catch
    set(figHandle, 'Color', 'w');
end
set(figHandle, 'Color', 'w');
drawnow;
exportgraphics(figHandle, figPath, 'Resolution', 200, 'BackgroundColor', 'white');
end
