function summary = run_workspace_extended_nltha_ID2433(outName, backboneSet, varargin)
% Run the full NLTHA of one ground-motion record through workspace/model and plot it.
% backboneSet selects the input as in workspace_ID2433 (default 'input_data').
%
% Name-value options:
%   'Record'  PEER AT2 file in g  (default Building ID2433/ground_motions/elCentro.at2)
%   'Scale'   multiplier applied to the record (default 1)
%   'Plots'   false writes response.csv, response.mat and summary.json only
%
% Example: run_workspace_extended_nltha_ID2433('', '', 'Record', file, 'Scale', 2.5)
%
% Default folder (since 2026-10-16): results/simulink/<record>_scale_<s>/rom_hybrid
% for 'input_data', .../rom_<set> for any other set. outName may be any
% '/'-separated path under results/. Older runs are in results/simulink/archive/.
if nargin < 2 || isempty(backboneSet), backboneSet = 'input_data'; end
backboneSet = char(backboneSet);

root = fileparts(fileparts(mfilename('fullpath')));
modelFolder = fullfile(root, 'model_and_hysteresis_simulink');
defaultRecord = fullfile(fileparts(root), 'ground_motions', 'elCentro.at2');  % shared record folder

parser = inputParser;
parser.addParameter('Record', defaultRecord, @(v) ischar(v) || isstring(v));
parser.addParameter('Scale', 1, ...
    @(v) isnumeric(v) && isscalar(v) && isfinite(v) && v > 0);
parser.addParameter('Plots', true, @(v) islogical(v) && isscalar(v));
parser.parse(varargin{:});
opts = parser.Results;

addpath(modelFolder);
groundMotion = load_ground_motion_ID2433(opts.Record, opts.Scale);
ag_input = groundMotion.ag_input;
groundMotionEndTime = groundMotion.end_time_s;
recordLabel = sprintf('%s, scale %g', groundMotion.record_name, ...
    groundMotion.scale_factor);

if nargin < 1 || isempty(outName)
    if strcmp(backboneSet, 'input_data')
        outName = ['simulink/' groundMotion.run_tag '/rom_hybrid'];
    else
        outName = ['simulink/' groundMotion.run_tag '/rom_' backboneSet];
    end
end
outName = char(outName);
if isempty(regexp(outName, '^[A-Za-z0-9_-]+(/[A-Za-z0-9_-]+)*$', 'once'))
    error('ID2433:ResultFolder', ...
        'outName must be a folder path of letters, digits, _ and - separated by /.');
end
outFolder = fullfile(root, 'results', outName);
if ~isfolder(outFolder)
    mkdir(outFolder);
end

run(fullfile(modelFolder, 'workspace_ID2433.m'));

model = 'simulink_ID2433';
load_system(fullfile(modelFolder, [model '.slx']));
cleanupModel = onCleanup(@() close_system(model, 0)); %#ok<NASGU>

input = Simulink.SimulationInput(model);
names = {'Ts', 'Rs', 'Ms', 'Cs', 'backbone', ...
    'hysteresisInitialStates', 'ag_input', 'groundMotionEndTime'};
for k = 1:numel(names)
    input = input.setVariable(names{k}, eval(names{k}));
end
input = input.setModelParameter( ...
    'StartTime', '0', ...
    'StopTime', num2str(groundMotionEndTime, 17), ...
    'ReturnWorkspaceOutputs', 'on', ...
    'SimulationMode', 'normal');

fprintf('Running full NLTHA of %s with backbone set "%s"...\n', ...
    recordLabel, backboneSet);
started = tic;
output = sim(input);
elapsedSeconds = toc(started);

response = output.response;
time = response.Time(:);
data = squeeze(response.Data);
assert(size(data, 1) == numel(time) && size(data, 2) == 20, ...
    'Expected five channels in each of four response groups.');
assert(all(isfinite(data), 'all'), 'The response contains non-finite values.');
assert(abs(time(end) - groundMotionEndTime) < 1e-9, ...
    'The simulation did not complete the full ground-motion record.');

absoluteAcceleration = data(:, 1:5);
relativeAcceleration = data(:, 6:10);
interstoryDisplacement = data(:, 11:15);
storyRestoringForce = data(:, 16:20);
roofDisplacement = sum(interstoryDisplacement, 2);

minimumBackbone = reshape(arrayfun(@(b) b.dNeg(1), backbone), 1, []);
maximumBackbone = reshape(arrayfun(@(b) b.dPos(end), backbone), 1, []);
assert(all(interstoryDisplacement >= minimumBackbone - 1e-6, 'all') && ...
    all(interstoryDisplacement <= maximumBackbone + 1e-6, 'all'), ...
    'A response displacement exceeded the backbone domain.');

summary = struct( ...
    'status', 'completed', ...
    'backbone_set', backboneSet, ...
    'backbone_source', fullfile(backboneFolder, ...
        'envelope_points_all_roof_drifts.csv'), ...
    'end_time_s', time(end), ...
    'samples', numel(time), ...
    'elapsed_s', elapsedSeconds, ...
    'peak_abs_interstory_displacement_mm', ...
        max(abs(interstoryDisplacement), [], 1), ...
    'peak_abs_roof_displacement_mm', max(abs(roofDisplacement)), ...
    'peak_abs_story_force_kN', max(abs(storyRestoringForce), [], 1), ...
    'peak_abs_floor_acceleration_mm_s2', ...
        max(abs(absoluteAcceleration), [], 1), ...
    'story_minimum_displacement_mm', min(interstoryDisplacement, [], 1), ...
    'story_maximum_displacement_mm', max(interstoryDisplacement, [], 1), ...
    'backbone_minimum_mm', minimumBackbone, ...
    'backbone_maximum_mm', maximumBackbone);
recordFields = fieldnames(rmfield(groundMotion, {'ag_input', 'end_time_s'}));
for k = 1:numel(recordFields)
    summary.(recordFields{k}) = groundMotion.(recordFields{k});
end

save(fullfile(outFolder, 'response.mat'), ...
    'time', 'data', 'absoluteAcceleration', 'relativeAcceleration', ...
    'interstoryDisplacement', 'storyRestoringForce', ...
    'roofDisplacement', 'backbone', 'ag_input', 'summary');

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
responseTable = array2table( ...
    [time, absoluteAcceleration, relativeAcceleration, ...
     interstoryDisplacement, storyRestoringForce, roofDisplacement], ...
    'VariableNames', columnNames);
writetable(responseTable, fullfile(outFolder, 'response.csv'));

summaryFile = fullfile(outFolder, 'summary.json');
fid = fopen(summaryFile, 'w');
assert(fid > 0, 'Could not open the summary JSON for writing.');
cleanupSummary = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s\n', jsonencode(summary, 'PrettyPrint', true));

if ~opts.Plots
    fprintf('Completed full NLTHA (no plots) and saved outputs to: %s\n', outFolder);
    return
end

storyColors = [ ...
    0.16 0.38 0.68; ...
    0.82 0.49 0.12; ...
    0.43 0.52 0.20; ...
    0.65 0.36 0.59; ...
    0.25 0.57 0.62];

% Show figures during interactive MATLAB runs while retaining saved PNGs.
plotVisibility = 'off';
if usejava('desktop'), plotVisibility = 'on'; end

fig = figure('Visible', plotVisibility, 'Color', 'w', ...
    'Position', [80 80 1400 850]);
layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
storyLimit = 1.08 * max(abs(interstoryDisplacement), [], 'all');
for story = 1:5
    ax = nexttile(layout);
    plot(ax, time, interstoryDisplacement(:, story), ...
        'Color', storyColors(story, :), 'LineWidth', 0.9);
    yline(ax, 0, '-', 'Color', [0.65 0.67 0.70]);
    grid(ax, 'on');
    xlim(ax, [time(1), time(end)]);
    ylim(ax, [-storyLimit, storyLimit]);
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'Displacement (mm)');
    title(ax, sprintf('Story %d', story));
end
ax = nexttile(layout);
plot(ax, time, roofDisplacement, 'Color', [0.12 0.18 0.24], ...
    'LineWidth', 1.0);
yline(ax, 0, '-', 'Color', [0.65 0.67 0.70]);
grid(ax, 'on');
xlim(ax, [time(1), time(end)]);
xlabel(ax, 'Time (s)');
ylabel(ax, 'Roof displacement (mm)');
title(ax, 'Roof');
title(layout, sprintf('ID2433 full NLTHA displacement histories | %s | %s', ...
    recordLabel, backboneSet), 'Interpreter', 'none');
exportgraphics(fig, fullfile(outFolder, 'displacement_histories.png'), ...
    'Resolution', 200);
if strcmp(plotVisibility, 'off'), close(fig); end

fig = figure('Visible', plotVisibility, 'Color', 'w', ...
    'Position', [80 80 1400 850]);
layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
xLimit = 1.08 * max(abs(interstoryDisplacement), [], 'all');
yLimit = 1.08 * max(abs(storyRestoringForce), [], 'all');
for story = 1:5
    ax = nexttile(layout);
    plot(ax, interstoryDisplacement(:, story), ...
        storyRestoringForce(:, story), ...
        'Color', storyColors(story, :), 'LineWidth', 0.9);
    xline(ax, 0, '-', 'Color', [0.70 0.72 0.74]);
    yline(ax, 0, '-', 'Color', [0.70 0.72 0.74]);
    grid(ax, 'on');
    xlim(ax, [-xLimit, xLimit]);
    ylim(ax, [-yLimit, yLimit]);
    xlabel(ax, 'Interstory displacement (mm)');
    ylabel(ax, 'Restoring force (kN)');
    title(ax, sprintf('Story %d', story));
end
ax = nexttile(layout);
axis(ax, 'off');
text(ax, 0.05, 0.75, sprintf('Record: %s\nEnd time: %.2f s\nSamples: %d', ...
    recordLabel, time(end), numel(time)), 'FontSize', 12, ...
    'Color', [0.20 0.22 0.25], 'Interpreter', 'none');
title(layout, sprintf('ID2433 full NLTHA restoring-force loops | %s | %s', ...
    recordLabel, backboneSet), 'Interpreter', 'none');
exportgraphics(fig, fullfile(outFolder, 'hysteresis_loops.png'), ...
    'Resolution', 200);
if strcmp(plotVisibility, 'off'), close(fig); end

fig = figure('Visible', plotVisibility, 'Color', 'w', ...
    'Position', [80 80 1400 850]);
layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
accelerationLimit = 1.08 * max(abs(absoluteAcceleration), [], 'all');
for floorNumber = 1:5
    ax = nexttile(layout);
    plot(ax, time, absoluteAcceleration(:, floorNumber), ...
        'Color', storyColors(floorNumber, :), 'LineWidth', 0.8);
    yline(ax, 0, '-', 'Color', [0.65 0.67 0.70]);
    grid(ax, 'on');
    xlim(ax, [time(1), time(end)]);
    ylim(ax, [-accelerationLimit, accelerationLimit]);
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'Acceleration (mm/s^2)');
    title(ax, sprintf('Floor %d', floorNumber));
end
ax = nexttile(layout);
axis(ax, 'off');
text(ax, 0.05, 0.75, sprintf('Peak roof displacement: %.3f mm\nFull record completed: %.2f s', ...
    summary.peak_abs_roof_displacement_mm, time(end)), ...
    'FontSize', 12, 'Color', [0.20 0.22 0.25]);
title(layout, sprintf('ID2433 absolute floor accelerations | %s | %s', ...
    recordLabel, backboneSet), 'Interpreter', 'none');
exportgraphics(fig, fullfile(outFolder, 'absolute_floor_accelerations.png'), ...
    'Resolution', 200);
if strcmp(plotVisibility, 'off'), close(fig); end

fig = figure('Visible', plotVisibility, 'Color', 'w', ...
    'Position', [80 80 1200 520]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
ax = nexttile(layout);
bars = bar(ax, 1:5, summary.peak_abs_interstory_displacement_mm, ...
    'FaceColor', 'flat');
bars.CData = storyColors;
grid(ax, 'on');
ylim(ax, [0, 1.15 * max(summary.peak_abs_interstory_displacement_mm)]);
xticks(ax, 1:5);
xlabel(ax, 'Story');
ylabel(ax, 'Peak absolute displacement (mm)');
title(ax, 'Interstory displacement peaks');
ax = nexttile(layout);
bars = bar(ax, 1:5, summary.peak_abs_story_force_kN, ...
    'FaceColor', 'flat');
bars.CData = storyColors;
grid(ax, 'on');
ylim(ax, [0, 1.15 * max(summary.peak_abs_story_force_kN)]);
xticks(ax, 1:5);
xlabel(ax, 'Story');
ylabel(ax, 'Peak absolute restoring force (kN)');
title(ax, 'Restoring-force peaks');
title(layout, sprintf('ID2433 peak-response summary | full NLTHA | %s', ...
    recordLabel), 'Interpreter', 'none');
exportgraphics(fig, fullfile(outFolder, 'peak_response_summary.png'), ...
    'Resolution', 200);
if strcmp(plotVisibility, 'off'), close(fig); end

fprintf('Completed full NLTHA and saved outputs to: %s\n', outFolder);
disp(summary);
end
