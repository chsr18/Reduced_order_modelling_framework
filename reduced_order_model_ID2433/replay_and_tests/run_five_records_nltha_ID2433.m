function results = run_five_records_nltha_ID2433(varargin)
%RUN_FIVE_RECORDS_NLTHA_ID2433  ROM NLTHA of the five project records, each compared with its reference.
%
% PURPOSE
%   Run the Simulink ROM (simulink_ID2433) under each of the five ground
%   motions in the shared Building ID2433/ground_motions at scale 1, compare each
%   run with the matched intermediate-fidelity (OpenSees) run of the same
%   record, then summarise all five comparisons in one table and figure.
%
% INPUTS (name-value pairs, all optional)
%   'BackboneSet'  backbone set, as in workspace_ID2433 (default 'input_data').
%   'Python'       Python interpreter for the comparison steps (default 'python').
%
% PROCESS
%   1) For each record file (El Centro N-S, RSN953 MUL009 / MUL279,
%      RSN900 YER270 / YER360): run_nltha_my_run_ID2433('Record', file,
%      'Scale', 1, 'BackboneSet', set), which simulates the whole record and
%      writes the response files and comparison/ to
%      results/simulink/<record>_scale_1/rom_hybrid/ ('input_data') or
%      .../rom_<set>/ (any other set). The reference must already exist in
%      results/simulink/<record>_scale_1/reference_opensees/
%      (python_scripts/run_matched_reference_ID2433.py).
%   2) python_scripts/summarize_five_records_nltha_ID2433.py reads the five
%      comparison_metrics.csv files and writes results/simulink/five_records_summary/.
%
% OUTPUTS
%   results - 1 x 5 struct array returned by run_nltha_my_run_ID2433
%             (out_folder, run, comparison, comparison_folder).
%   Files under results/ as described in PROCESS.
%
% ASSUMPTIONS
%   Units: mm, kN, s. Each record is an unscaled PEER AT2 file in g. A run that
%   leaves its backbone range stops early (the summary records the end time).
%   A record without a reference keeps its response files but no comparison.

parser = inputParser;
parser.addParameter('BackboneSet', 'input_data', @(v) ischar(v) || isstring(v));
parser.addParameter('Python', 'python', @(v) ischar(v) || isstring(v));
parser.parse(varargin{:});
opts = parser.Results;

root = fileparts(fileparts(mfilename('fullpath')));
modelFolder = fullfile(root, 'model_and_hysteresis_simulink');
addpath(modelFolder, fullfile(root, 'replay_and_tests'));
recordNames = {'elCentro.at2', 'RSN953_NORTHR_MUL009.AT2', ...
    'RSN953_NORTHR_MUL279.AT2', 'RSN900_LANDERS_YER270.AT2', ...
    'RSN900_LANDERS_YER360.AT2'};

results = struct('out_folder', {}, 'run', {}, 'comparison', {}, ...
    'comparison_folder', {});
% INPUT:      recordNames - five AT2 file names in Building ID2433/ground_motions
% OPERATION:  simulate one record at scale 1 and compare it with its reference
% OUTPUT:     results(k) - output folder, run summary and comparison summary
% STOPS WHEN: all five records are done
for k = 1:numel(recordNames)
    file = fullfile(fileparts(root), 'ground_motions', recordNames{k});  % shared record folder
    gm = load_ground_motion_ID2433(file, 1);
    fprintf('\n=== %d/%d: %s -> results/simulink/%s/ ===\n', k, numel(recordNames), ...
        gm.record_name, gm.run_tag);
    % The default Out puts each backbone set in its own subfolder of the
    % earthquake folder, so different sets never overwrite each other.
    results(k) = run_nltha_my_run_ID2433('Record', file, 'Scale', 1, ...
        'BackboneSet', char(opts.BackboneSet), ...
        'Python', char(opts.Python));  % main update: one record's run + comparison
end

script = fullfile(root, 'python_scripts', 'summarize_five_records_nltha_ID2433.py');
[status, output] = system(sprintf('"%s" "%s"', char(opts.Python), script));
disp(output);
if status ~= 0
    warning('ID2433:FiveRecordSummary', 'The five-record summary failed (exit %d).', status);
end
end
