function summary = show_latest_simulink_results_ID2433(source, outName, groundMotion)
% Show and save the response from the last direct Simulink Run-button run.
% Run this after simulink_ID2433 finishes. The model logs its 20-channel
% Mux as out.response in the MATLAB base workspace.
%
% Optional: pass a Simulink.SimulationOutput or a saved response.mat path.
% Example: show_latest_simulink_results_ID2433( ...
%     fullfile('results','simulink','elCentro_scale_1','rom_hybrid','response.mat'))
%
% outName (optional): folder under results/, '/'-separated; default
% 'simulink/latest_simulink_run'.
%
% groundMotion (optional) is the struct excitation_ID2433 leaves in the base
% workspace; its record name, SHA-256 and scale go into summary.json. When
% `out` is taken from the base workspace, `groundMotion` is taken from there too.

if nargin < 2 || isempty(outName), outName = 'simulink/latest_simulink_run'; end
if ~(ischar(outName) || isstring(outName)) || ...
        isempty(regexp(char(outName), '^[A-Za-z0-9_-]+(/[A-Za-z0-9_-]+)*$', 'once'))
    error('ID2433:ResultFolder', ...
        'outName must be a folder path of letters, digits, _ and - separated by /.');
end
if nargin < 3, groundMotion = []; end

if nargin < 1 || isempty(source)
    if ~evalin('base', 'exist(''out'', ''var'')')
        error('ID2433:NoSimulationOutput', [ ...
            'No ''out'' variable was found in the MATLAB base workspace. ' ...
            'Run simulink_ID2433, then call show_latest_simulink_results_ID2433.']);
    end
    source = evalin('base', 'out');
    if isempty(groundMotion) && evalin('base', 'exist(''groundMotion'', ''var'')')
        groundMotion = evalin('base', 'groundMotion');
    end
end

if ischar(source) || isstring(source)
    saved = load(source, 'time', 'data');
    time = saved.time(:);
    data = saved.data;
elseif isa(source, 'Simulink.SimulationOutput')
    response = source.response;
    time = response.Time(:);
    data = squeeze(response.Data);
elseif isa(source, 'timeseries')
    time = source.Time(:);
    data = squeeze(source.Data);
else
    error('ID2433:ResultType', ...
        'Pass a Simulink.SimulationOutput, timeseries, or response.mat path.');
end

if size(data, 1) ~= numel(time) || size(data, 2) ~= 20
    error('ID2433:ResultChannels', ...
        'Expected 20 logged channels and one row per simulation time.');
end
if isempty(time) || ~all(isfinite(time)) || ~all(isfinite(data), 'all')
    error('ID2433:InvalidResults', 'The logged response is empty or non-finite.');
end

absoluteAcceleration = data(:, 1:5);
relativeAcceleration = data(:, 6:10);
interstoryDisplacement = data(:, 11:15);
storyRestoringForce = data(:, 16:20);
roofDisplacement = sum(interstoryDisplacement, 2);

root = fileparts(fileparts(mfilename('fullpath')));
outFolder = fullfile(root, 'results', char(outName));
if ~isfolder(outFolder), mkdir(outFolder); end

columnNames = [{'time_s'}, ...
    arrayfun(@(s) sprintf('floor_%d_absolute_acceleration_mm_s2', s), ...
        1:5, 'UniformOutput', false), ...
    arrayfun(@(s) sprintf('floor_%d_relative_acceleration_mm_s2', s), ...
        1:5, 'UniformOutput', false), ...
    arrayfun(@(s) sprintf('story_%d_displacement_mm', s), ...
        1:5, 'UniformOutput', false), ...
    arrayfun(@(s) sprintf('story_%d_restoring_force_kN', s), ...
        1:5, 'UniformOutput', false), ...
    {'roof_displacement_mm'}];
responseTable = array2table([time, absoluteAcceleration, ...
    relativeAcceleration, interstoryDisplacement, storyRestoringForce, ...
    roofDisplacement], 'VariableNames', columnNames);
writetable(responseTable, fullfile(outFolder, 'response.csv'));

summary = struct( ...
    'end_time_s', time(end), ...
    'samples', numel(time), ...
    'peak_abs_interstory_displacement_mm', ...
        max(abs(interstoryDisplacement), [], 1), ...
    'peak_abs_roof_displacement_mm', max(abs(roofDisplacement)), ...
    'peak_abs_story_force_kN', max(abs(storyRestoringForce), [], 1), ...
    'peak_abs_floor_acceleration_mm_s2', ...
        max(abs(absoluteAcceleration), [], 1));
if ~isempty(groundMotion)
    recordFields = fieldnames(rmfield(groundMotion, {'ag_input', 'end_time_s'}));
    for k = 1:numel(recordFields)
        summary.(recordFields{k}) = groundMotion.(recordFields{k});
    end
end
fid = fopen(fullfile(outFolder, 'summary.json'), 'w');
assert(fid > 0, 'Could not write the simulation summary.');
fileCleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s\n', jsonencode(summary, 'PrettyPrint', true));

visibility = 'off';
if usejava('desktop'), visibility = 'on'; end
colors = lines(5);

fig = figure('Name', 'ID2433 displacement histories', ...
    'Visible', visibility, 'Color', 'w', 'Position', [80 80 1300 780]);
layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact');
for story = 1:5
    ax = nexttile(layout);
    plot(ax, time, interstoryDisplacement(:, story), ...
        'Color', colors(story, :));
    grid(ax, 'on');
    xlabel(ax, 'Time (s)'); ylabel(ax, 'Displacement (mm)');
    title(ax, sprintf('Story %d', story));
end
ax = nexttile(layout);
plot(ax, time, roofDisplacement, 'Color', [0.15 0.18 0.23]);
grid(ax, 'on');
xlabel(ax, 'Time (s)'); ylabel(ax, 'Displacement (mm)');
title(ax, 'Roof');
title(layout, 'ID2433 Simulink displacement response');
exportgraphics(fig, fullfile(outFolder, 'displacement_histories.png'), ...
    'Resolution', 180);
if strcmp(visibility, 'off'), close(fig); end

fig = figure('Name', 'ID2433 hysteresis loops', ...
    'Visible', visibility, 'Color', 'w', 'Position', [100 100 1300 780]);
layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact');
for story = 1:5
    ax = nexttile(layout);
    plot(ax, interstoryDisplacement(:, story), ...
        storyRestoringForce(:, story), 'Color', colors(story, :));
    grid(ax, 'on');
    xlabel(ax, 'Displacement (mm)'); ylabel(ax, 'Restoring force (kN)');
    title(ax, sprintf('Story %d', story));
end
title(layout, 'ID2433 Simulink restoring-force loops');
exportgraphics(fig, fullfile(outFolder, 'hysteresis_loops.png'), ...
    'Resolution', 180);
if strcmp(visibility, 'off'), close(fig); end

fig = figure('Name', 'ID2433 floor accelerations', ...
    'Visible', visibility, 'Color', 'w', 'Position', [120 120 1300 780]);
layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact');
for floorNumber = 1:5
    ax = nexttile(layout);
    plot(ax, time, absoluteAcceleration(:, floorNumber), ...
        'Color', colors(floorNumber, :));
    grid(ax, 'on');
    xlabel(ax, 'Time (s)'); ylabel(ax, 'Acceleration (mm/s^2)');
    title(ax, sprintf('Floor %d', floorNumber));
end
title(layout, 'ID2433 Simulink absolute floor accelerations');
exportgraphics(fig, fullfile(outFolder, 'absolute_floor_accelerations.png'), ...
    'Resolution', 180);
if strcmp(visibility, 'off'), close(fig); end

fig = figure('Name', 'ID2433 peak response', ...
    'Visible', visibility, 'Color', 'w', 'Position', [140 140 1100 500]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
ax = nexttile(layout);
bar(ax, 1:5, summary.peak_abs_interstory_displacement_mm);
grid(ax, 'on');
xlabel(ax, 'Story'); ylabel(ax, 'Peak displacement (mm)');
title(ax, 'Interstory displacement');
ax = nexttile(layout);
bar(ax, 1:5, summary.peak_abs_story_force_kN);
grid(ax, 'on');
xlabel(ax, 'Story'); ylabel(ax, 'Peak restoring force (kN)');
title(ax, 'Story restoring force');
title(layout, 'ID2433 Simulink peak response');
exportgraphics(fig, fullfile(outFolder, 'peak_response_summary.png'), ...
    'Resolution', 180);
if strcmp(visibility, 'off'), close(fig); end

fprintf('Displayed results and saved them to: %s\n', outFolder);
disp(summary);
end
