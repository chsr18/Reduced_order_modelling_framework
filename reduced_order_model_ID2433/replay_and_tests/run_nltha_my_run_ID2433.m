function result = run_nltha_my_run_ID2433(varargin)
%RUN_NLTHA_MY_RUN_ID2433  One command: run the NLTHA and compare it to the reference.
%
% Produces, in a single results folder, the response plots of the active
% Simulink model and the overlay against the intermediate-fidelity run of the
% same record and scale. This chains two steps that were previously separate
% commands writing two sibling folders (results/nltha_my_run and
% results/nltha_my_run_vs_intermediate).
%
%   run_nltha_my_run_ID2433
%       Loads workspace_ID2433 and El Centro at scale 1, simulates
%       simulink_ID2433 over the full record, then writes everything to
%       results/simulink/elCentro_scale_1/rom_hybrid/.
%
%   run_nltha_my_run_ID2433('Record', file, 'Scale', 2.5)
%       Any PEER AT2 record and scale -> results/simulink/<record>_scale_2p5/rom_hybrid/.
%       Produce the matching reference first (it goes to
%       results/simulink/<record>_scale_2p5/reference_opensees/):
%         python python_scripts/run_matched_reference_ID2433.py --record file --scale 2.5
%
% Results layout (one folder per earthquake record and scale, 2026-10-16):
%   results/simulink/<record>_scale_<s>/reference_opensees/   OpenSees reference
%   results/simulink/<record>_scale_<s>/rom_hybrid/           BackboneSet 'input_data'
%   results/simulink/<record>_scale_<s>/rom_<set>/            any other BackboneSet
%
%   run_nltha_my_run_ID2433('Source', 'base')
%       Skips the simulation and uses the `out` variable that the Simulink
%       Run button leaves in the base workspace, with the `groundMotion`
%       that excitation_ID2433 loaded. Use this when you have just pressed
%       Run yourself.
%
% Name-value options:
%   'Out'          Folder under results/, '/'-separated (default: the layout
%                  above; 'simulink/latest_simulink_run' with Source 'base')
%   'BackboneSet'  As in workspace_ID2433            (default 'input_data')
%   'Record'       PEER AT2 file in g                (default El Centro N-S)
%   'Scale'        Multiplier on the record          (default 1)
%   'Reference'    results/ folder of the matched reference run (default:
%                  simulink/<record>_scale_<s>/reference_opensees, the folder
%                  run_matched_reference_ID2433.py writes by default)
%   'Source'       'simulate' (default) or 'base'
%   'Compare'      true (default) or false           - skip the Python step
%   'Python'       Interpreter to call               (default 'python')
%
% Output folder layout:
%   results/<Out>/response.csv                    20 logged channels
%   results/<Out>/summary.json                    peaks and run metadata
%   results/<Out>/displacement_histories.png      x vs t, five stories + roof
%   results/<Out>/hysteresis_loops.png
%   results/<Out>/absolute_floor_accelerations.png
%   results/<Out>/peak_response_summary.png
%   results/<Out>/comparison/full_response_overlay.png        vs reference
%   results/<Out>/comparison/history_difference.png
%   results/<Out>/comparison/peak_displacement_comparison.png
%   results/<Out>/comparison/comparison_metrics.csv
%   results/<Out>/comparison/summary.json

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'model_and_hysteresis_simulink'), ...
        fullfile(root, 'replay_and_tests'));
elCentroFile = fullfile(fileparts(root), 'ground_motions', 'elCentro.at2');  % shared record folder

parser = inputParser;
parser.addParameter('Out', '', @(v) ischar(v) || isstring(v));
parser.addParameter('BackboneSet', 'input_data', @(v) ischar(v) || isstring(v));
parser.addParameter('Record', elCentroFile, @(v) ischar(v) || isstring(v));
parser.addParameter('Scale', 1, ...
    @(v) isnumeric(v) && isscalar(v) && isfinite(v) && v > 0);
parser.addParameter('Reference', '', @(v) ischar(v) || isstring(v));
parser.addParameter('Source', 'simulate', ...
    @(v) any(strcmpi(v, {'simulate', 'base'})));
parser.addParameter('Compare', true, @(v) islogical(v) && isscalar(v));
parser.addParameter('Python', 'python', @(v) ischar(v) || isstring(v));
parser.parse(varargin{:});
opts = parser.Results;

backboneSet = char(opts.BackboneSet);
outName = char(opts.Out);
if isempty(outName)
    if strcmpi(opts.Source, 'base')
        outName = 'simulink/latest_simulink_run';
    else
        % One folder per earthquake record and scale; the ROM run of a
        % backbone set is a subfolder next to the OpenSees reference.
        gm = load_ground_motion_ID2433(opts.Record, opts.Scale);
        outName = ['simulink/' gm.run_tag '/' romFolderName(backboneSet)];
    end
end
if isempty(regexp(outName, '^[A-Za-z0-9_-]+(/[A-Za-z0-9_-]+)*$', 'once'))
    error('ID2433:ResultFolder', ...
        'Out must be a folder path of letters, digits, _ and - separated by /.');
end
outFolder = fullfile(root, 'results', outName);

%% Step 1 - response of the active model
if strcmpi(opts.Source, 'base')
    if ~all(ismember({'Record', 'Scale'}, parser.UsingDefaults))
        error('ID2433:RecordWithBase', ['Record and Scale apply only when ' ...
            'simulating. A Run-button result used whatever excitation_ID2433 ' ...
            'loaded (set groundMotionFile / groundMotionScale before it).']);
    end
    fprintf('Step 1/2: using the `out` variable from the base workspace.\n');
    if ~evalin('base', 'exist(''out'', ''var'')')
        error('ID2433:NoSimulationOutput', [ ...
            'No `out` variable in the base workspace. Press Run on ' ...
            'simulink_ID2433 first, or call this function without ' ...
            '''Source'', ''base'' to simulate here.']);
    end
    groundMotion = [];
    if evalin('base', 'exist(''groundMotion'', ''var'')')
        groundMotion = evalin('base', 'groundMotion');
    end
    runSummary = show_latest_simulink_results_ID2433( ...
        evalin('base', 'out'), outName, groundMotion);
else
    fprintf('Step 1/2: simulating simulink_ID2433 (backbone set "%s")...\n', ...
        backboneSet);
    runSummary = run_workspace_extended_nltha_ID2433(outName, backboneSet, ...
        'Record', opts.Record, 'Scale', opts.Scale);
end

responseFile = fullfile(outFolder, 'response.csv');
assert(isfile(responseFile), 'ID2433:NoResponse', ...
    'Step 1 did not write %s.', responseFile);

result = struct('out_folder', outFolder, 'run', runSummary, ...
    'comparison', [], 'comparison_folder', '');

if ~opts.Compare
    fprintf('Step 2/2: skipped (Compare = false).\n');
    fprintf('Outputs: %s\n', outFolder);
    return
end

%% Step 2 - overlay against the intermediate-fidelity reference
referenceName = char(opts.Reference);
if isempty(referenceName)
    referenceName = default_reference_folder(runSummary, elCentroFile);
end
if isempty(regexp(referenceName, '^[A-Za-z0-9_-]+(/[A-Za-z0-9_-]+)*$', 'once'))
    error('ID2433:ResultFolder', ...
        'Reference must be a folder path of letters, digits, _ and - separated by /.');
end
referenceFile = fullfile(root, 'results', referenceName, ...
    'interstorey_displacement_from_gravity.csv');
if ~isfile(referenceFile)
    warning('ID2433:NoReference', ['Reference run not found at %s. ' ...
        'Skipping the comparison; the response plots in %s are complete. ' ...
        'Produce it with python_scripts/run_matched_reference_ID2433.py.'], ...
        referenceFile, outFolder);
    return
end

script = fullfile(root, 'python_scripts', ...
    'compare_workspace_nltha_to_intermediate_ID2433.py');
assert(isfile(script), 'ID2433:NoCompareScript', ...
    'Comparison script not found: %s', script);

label = sprintf('Simulink (my run, %s)', strrep(backboneSet, '_', ' '));
command = sprintf(['"%s" "%s" --sim-folder "%s" --reference-folder "%s" ' ...
    '--out "%s/comparison" --label "%s"'], ...
    char(opts.Python), script, outName, referenceName, outName, label);

fprintf('Step 2/2: comparing against the intermediate-fidelity run...\n');
[status, output] = system(command);
disp(output);
if status ~= 0
    warning('ID2433:CompareFailed', ['The comparison step failed ' ...
        '(exit %d). The response plots in %s are complete; rerun the ' ...
        'comparison with:\n  %s'], status, outFolder, command);
    return
end

comparisonFolder = fullfile(outFolder, 'comparison');
result.comparison_folder = comparisonFolder;
summaryFile = fullfile(comparisonFolder, 'summary.json');
if isfile(summaryFile)
    result.comparison = jsondecode(fileread(summaryFile));
end

fprintf('\nDone. Everything is in one folder:\n  %s\n', outFolder);
fprintf('  response.csv, summary.json\n');
fprintf('  displacement_histories.png   <- x vs t\n');
fprintf('  hysteresis_loops.png, absolute_floor_accelerations.png, peak_response_summary.png\n');
fprintf('  comparison/full_response_overlay.png   <- vs intermediate fidelity\n');
fprintf('  comparison/history_difference.png, peak_displacement_comparison.png\n');
fprintf('  comparison/comparison_metrics.csv, comparison/summary.json\n');
end


function name = default_reference_folder(runSummary, elCentroFile)
%DEFAULT_REFERENCE_FOLDER  results/ folder of the OpenSees run matching a ROM run.
%
% PURPOSE     Find the reference that run_matched_reference_ID2433.py wrote
%             for the same record and scale.
% INPUTS      runSummary   - struct, the ROM run summary (run_tag when known);
%             elCentroFile - char, the default record file.
% PROCESS     simulink/<run_tag>/reference_opensees. A Run-button result
%             without record information is taken as El Centro at scale 1,
%             and the comparison script warns that it cannot check the input.
% OUTPUTS     name - char, folder path under results/ ('/'-separated).
% ASSUMPTIONS The reference sits in the same earthquake folder as the ROM run.
if isfield(runSummary, 'run_tag')
    tag = runSummary.run_tag;
else
    elCentro = load_ground_motion_ID2433(elCentroFile);
    tag = elCentro.run_tag;
end
name = ['simulink/' tag '/reference_opensees'];
end


function name = romFolderName(backboneSet)
%ROMFOLDERNAME  Subfolder of a ROM run inside its earthquake folder.
%
% PURPOSE     Same folder name in every runner (MATLAB and Python).
% INPUTS      backboneSet - char, 'input_data' or a folder of input_data_sets.
% PROCESS     'input_data' -> 'rom_hybrid'; any other set -> 'rom_<set>'.
% OUTPUTS     name - char.
% ASSUMPTIONS input_data is the hybrid backbone.
if strcmp(backboneSet, 'input_data')
    name = 'rom_hybrid';
else
    name = ['rom_' backboneSet];
end
end
