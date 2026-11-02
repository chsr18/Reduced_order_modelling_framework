function summary = replay_cyclic_pushover_hysteresis_ID2433(varargin)
%REPLAY_CYCLIC_PUSHOVER_HYSTERESIS_ID2433  Drive the ROM hysteresis law with frame-model cyclic-pushover drifts.
%
% PURPOSE
%   Test the peak-oriented hysteresis law on its own: feed each storey's
%   interstorey-drift history from its own storey-targeted cyclic pushover of
%   the intermediate-fidelity frame model into peak_oriented_step_ID2433 and
%   save the ROM force next to the frame-model force at every step.
%
% INPUTS (name-value pairs, all optional)
%   'BackboneSet'  backbone folder in model_and_hysteresis_simulink/input_data_sets
%                  (default 'storey_targeted_patterns', built from the same
%                  cyclic runs, so the envelopes agree by construction).
%   'OutFolder'    output folder (default results/simulink/diagnostics/
%                  hysteresis_replay_<BackboneSet>).
%
% PROCESS
%   1) Load the backbone with load_backbone_ID2433.
%   2) For storey s = 1..5, read intermidiate_fidelity_ID2433_lumped_plasticity/
%      backbone_extraction_results/<run s>/all_accepted_stories.csv, keep the
%      rows of storey s in step order: drift d = interstory_disp_rel_gravity_mm
%      (mm) and force F_ref = story_restoring_force (kN, frame + P-delta, the
%      same quantity the backbone was built from).
%   3) Cut the history at the first drift outside the calibrated backbone
%      range (the ROM never extrapolates).
%   4) Starting from peak_oriented_initial_state_ID2433, call
%      peak_oriented_step_ID2433 at every accepted frame step and commit the
%      returned state each time (a quasi-static path has no rejected trials).
%   5) Write replay_story<s>.csv with step_index, target_story_drift, d,
%      F_ref and F_rom, plus replay_summary.json.
%
% OUTPUTS
%   summary - 1 x 5 struct: storey, source run, rows replayed, rows available,
%             cut drift (mm, NaN if the whole history fits).
%   Files in OutFolder as described in PROCESS; plot them with
%   python_scripts/plot_hysteresis_replay_ID2433.py.
%
% ASSUMPTIONS
%   Units: mm, kN. Drift is gravity-relative, as in the backbone files. The
%   frame-model steps are pseudo-time ordered by step_index. Only the target
%   storey of each run is replayed: the other storeys of that run stay nearly
%   elastic and are not the storey whose backbone came from it.

parser = inputParser;
parser.addParameter('BackboneSet', 'storey_targeted_patterns', ...
    @(v) ischar(v) || isstring(v));
parser.addParameter('OutFolder', '', @(v) ischar(v) || isstring(v));
parser.parse(varargin{:});
opts = parser.Results;
backboneSet = char(opts.BackboneSet);

root = fileparts(fileparts(mfilename('fullpath')));
modelFolder = fullfile(root, 'model_and_hysteresis_simulink');
addpath(modelFolder);
backbone = load_backbone_ID2433(fullfile(modelFolder, 'input_data_sets', backboneSet));

outFolder = char(opts.OutFolder);
if isempty(outFolder)
    outFolder = fullfile(root, 'results', 'simulink', 'diagnostics', ...
        ['hysteresis_replay_' backboneSet]);
end
if ~isfolder(outFolder)
    mkdir(outFolder);
end

% Cyclic runs whose target storey supplied each storey's backbone
% (manifest.json of storey_targeted_patterns, "yield_histories").
extractionRoot = fullfile(fileparts(root), 'intermidiate_fidelity_ID2433_lumped_plasticity', ...
    'backbone_extraction_results');
runNames = {'story1_modal_pattern', 'story2_modal_pattern', ...
    'story3_modal_pattern', 'story4_modal_pattern_extended', ...
    'story5_modal_pattern'};

summary = struct('storey', {}, 'source_run', {}, 'rows_replayed', {}, ...
    'rows_available', {}, 'cut_at_drift_mm', {});

% INPUT:      runNames{s} - cyclic run of storey s; backbone(s) - its envelope
% OPERATION:  replay that storey's drift history through the ROM law
% OUTPUT:     replay_story<s>.csv and summary(s)
% STOPS WHEN: all five storeys are done
for s = 1:5
    csvFile = fullfile(extractionRoot, runNames{s}, 'all_accepted_stories.csv');
    importOpts = detectImportOptions(csvFile);
    importOpts.SelectedVariableNames = {'step_index', 'target_story_drift', ...
        'story', 'interstory_disp_rel_gravity_mm', 'story_restoring_force'};
    T = readtable(csvFile, importOpts);
    T = sortrows(T(T.story == s, :), 'step_index');
    d = T.interstory_disp_rel_gravity_mm;
    FRef = T.story_restoring_force;

    % Keep the history up to (not including) the first drift beyond the
    % backbone ends; later points cannot be evaluated by the ROM.
    outside = find(d < backbone(s).dNeg(1) | d > backbone(s).dPos(end), 1);
    if isempty(outside)
        nKeep = numel(d);
        cutDrift = NaN;
    else
        nKeep = outside - 1;
        cutDrift = d(outside);
    end

    FRom = zeros(nKeep, 1);
    state = peak_oriented_initial_state_ID2433();
    % INPUT:      d(1:nKeep) - frame-model drift history of storey s, mm
    % OPERATION:  evaluate the ROM law at the next drift and commit its state
    % OUTPUT:     FRom - ROM restoring force, kN, nKeep x 1
    % STOPS WHEN: k reaches nKeep (last drift inside the backbone range)
    for k = 1:nKeep
        [FRom(k), state] = peak_oriented_step_ID2433(d(k), state, s, backbone);  % main update: ROM force
    end

    out = table(T.step_index(1:nKeep), T.target_story_drift(1:nKeep), ...
        d(1:nKeep), FRef(1:nKeep), FRom, 'VariableNames', ...
        {'step_index', 'target_story_drift', 'drift_mm', 'F_ref_kN', 'F_rom_kN'});
    writetable(out, fullfile(outFolder, sprintf('replay_story%d.csv', s)));

    summary(s).storey = s;
    summary(s).source_run = runNames{s};
    summary(s).rows_replayed = nKeep;
    summary(s).rows_available = numel(d);
    summary(s).cut_at_drift_mm = cutDrift;
    fprintf('Storey %d: %d of %d steps replayed (%s)\n', s, nKeep, numel(d), runNames{s});
end

meta.backbone_set = backboneSet;
meta.storeys = summary;
fid = fopen(fullfile(outFolder, 'replay_summary.json'), 'w');
fprintf(fid, '%s', jsonencode(meta, 'PrettyPrint', true));
fclose(fid);
fprintf('Replay files written to %s\n', outFolder);
end
