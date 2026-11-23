function ida_rom_id2433(varargin)
%IDA_ROM_ID2433  Incremental dynamic analysis (IDA) of the ID2433 Simulink ROM.
%
%   ida_rom_id2433                                  all four records, then the figures
%   ida_rom_id2433('Records', {'GM-A1', 'GM-B1'})   only these records
%   ida_rom_id2433('PlotOnly', true)                summary and figures from stored runs
%
% PURPOSE
%   Scale each ground-motion record to increasing Sa(T1 = 1.84 s, 5%) levels,
%   run the five-storey Simulink reduced-order model (ROM) at every level until
%   a storey reaches the end of its backbone, store every run, and plot the IDA
%   curves (MIDR and roof drift against Sa(T1)) beside the intermediate-fidelity
%   (OpenSees) reference IDA.
%
% INPUTS (name-value pairs, all optional)
%   'Records'     cell array of record ids, any of 'GM-A1', 'GM-A2', 'GM-B1',
%                 'GM-B2' (default: all four, the records of the reference IDA).
%                 Several MATLAB sessions can each take a subset: every run
%                 writes only its own folder.
%   'SaLevels'    increasing target Sa(T1) values in g
%                 (default 0.05:0.05:2.00, the reference IDA grid).
%   'BackboneSet' backbone set read by workspace_ID2433 (default 'input_data').
%   'OutFolder'   results folder: a name inside calibration_ROM_IDA or an
%                 absolute path (default 'results_ida_rom', or
%                 'results_ida_rom_<set>' for another backbone set).
%   'Plots'       false skips the figures (default true).
%   'PlotOnly'    true runs no simulation: it rebuilds ida_summary.csv from
%                 the stored runs and redraws the figures (default false).
%
% PROCESS
%   1) Unscaled Sa(T1) of each record from
%      results_response_spectrum/Sa_summary_zeta0.05.csv.
%   2) ROM inputs built once by workspace_ID2433.m (storey transformation Ts,
%      masses Ms, Rayleigh damping Cs, backbone, fresh hysteresis states);
%      simulink_ID2433 loaded once.
%   3) For each record and each Sa level, in increasing order:
%        scale factor SF = Sa_target / Sa_unscaled, applied to every sample
%        (load_ground_motion_ID2433, the reader behind excitation_ID2433.m);
%        simulate the whole record with CaptureErrors on: a storey leaving its
%        backbone raises ID2433:BackboneRange in the S-function, which ends the
%        run but keeps the response logged up to that time;
%        peak drift ratio of storey i = max|delta_i(t)| / h_i,
%        MIDR = max over the five storeys,
%        roof drift ratio = max|sum_i delta_i(t)| / 20100 mm;
%        save <OutFolder>/<GM>/Sa_<x>g/response.mat and run_summary.json,
%        then rebuild <OutFolder>/ida_summary.csv from every stored run.
%      A record stops at its first failed level (no resurrection check), as
%      in the reference IDA. A level that already has run_summary.json is
%      read instead of rerun, so an interrupted IDA resumes where it stopped.
%   4) Figures (see OUTPUTS).
%
% OUTPUTS (files in OutFolder; the function returns nothing)
%   ida_summary.csv                        one row per run
%   <GM>/Sa_<x>g/run_summary.json          that row, signed storey extrema,
%                                          record checksum, error text
%   <GM>/Sa_<x>g/response.mat              time (s), interstoryDisplacement (mm),
%                                          storyRestoringForce (kN),
%                                          absoluteAcceleration (mm/s^2),
%                                          roofDisplacement (mm)
%   midr_vs_sa_rom.png                     ROM IDA curves of all records
%   midr_vs_sa_rom_vs_reference.png        ROM and reference, one panel per record
%   roof_drift_vs_sa_rom_vs_reference.png  the same for the roof drift ratio
%
% ASSUMPTIONS
%   Failure = any storey's interstorey displacement reaching either end of
%   its calibrated backbone; the ROM has no force-displacement data beyond
%   it. The S-function checks every solver trial, so a run stops at the
%   first trial outside the range, at most one solver step (<= 2 ms) early.
%   The drifts of a failed run are the values at termination - censored, not
%   the peaks the structure would have reached. Any other simulation error is
%   stored with status 'error' and also stops that record. Displacements are
%   relative to the gravity state, as the backbones are. Units: kN, mm, s;
%   Sa in g.

% INPUT:      k = 1..40, level numbers
% OPERATION:  multiply each level number by the 0.05 g step (vectorised)
% OUTPUT:     defaultLevels - 1 x 40 target Sa values in g, 0.05 to 2.00
% STOPS WHEN: all 40 levels are formed
defaultLevels = round(0.05 * (1:40), 2);  % main update: the Sa grid

parser = inputParser;
parser.addParameter('Records', {'GM-A1', 'GM-A2', 'GM-B1', 'GM-B2'}, ...
    @(v) iscellstr(v) || isstring(v));
parser.addParameter('SaLevels', defaultLevels, ...
    @(v) isnumeric(v) && isvector(v) && all(v > 0) && issorted(v));
parser.addParameter('BackboneSet', 'input_data', @(v) ischar(v) || isstring(v));
parser.addParameter('OutFolder', '', @(v) ischar(v) || isstring(v));
parser.addParameter('Plots', true, @(v) islogical(v) && isscalar(v));
parser.addParameter('PlotOnly', false, @(v) islogical(v) && isscalar(v));
parser.parse(varargin{:});
opts = parser.Results;

here = fileparts(mfilename('fullpath'));          % calibration_ROM_IDA
projectRoot = fileparts(here);                    % Building ID2433
modelFolder = fullfile(projectRoot, 'reduced_order_model_ID2433', 'model_and_hysteresis_simulink');
referenceFolder = fullfile(projectRoot, 'intermidiate_fidelity_ID2433_lumped_plasticity', 'ida_results');
addpath(modelFolder);

backboneSet = char(opts.BackboneSet);
outFolder = char(opts.OutFolder);
if isempty(outFolder)
    outFolder = 'results_ida_rom';
    if ~strcmp(backboneSet, 'input_data')
        outFolder = [outFolder '_' backboneSet];
    end
end
if ~java.io.File(outFolder).isAbsolute()
    outFolder = fullfile(here, outFolder);
end
[~, ~] = mkdir(outFolder);   % no warning when another session made it first

records = readRecords(here);
requested = cellstr(opts.Records);
unknown = setdiff(requested, {records.id});
assert(isempty(unknown), 'ID2433:IdaRecord', ...
    'Unknown record id(s): %s', strjoin(unknown, ', '));
records = records(ismember({records.id}, requested));
geometry = romGeometry(modelFolder, backboneSet);

if ~opts.PlotOnly
    rom = loadRomInputs(modelFolder, backboneSet, geometry);
    model = 'simulink_ID2433';
    load_system(fullfile(modelFolder, [model '.slx']));
    closeModel = onCleanup(@() close_system(model, 0)); %#ok<NASGU>
    checkModelWorkspace(model, ...
        [fieldnames(rom.variables); {'ag_input'; 'groundMotionEndTime'}]);
    fprintf('ROM IDA: backbone set "%s", records %s, %d Sa levels -> %s\n', ...
        backboneSet, strjoin({records.id}, ', '), numel(opts.SaLevels), outFolder);

    % INPUT:      records - selected records (struct array: id, name, file, saUnscaled)
    % OPERATION:  run one record's IDA (the level loop below)
    % OUTPUT:     run folders with response.mat and run_summary.json in outFolder
    % STOPS WHEN: every selected record is done
    for r = 1:numel(records)
        record = records(r);
        % INPUT:      opts.SaLevels - target Sa(T1) in g, increasing
        % OPERATION:  scale the record to one level and run it, or read the
        %             stored result of that level
        % OUTPUT:     row - one IDA point (struct), printed and stored on disk
        % STOPS WHEN: the record fails or its last level is done
        for level = 1:numel(opts.SaLevels)
            saTarget = opts.SaLevels(level);
            runFolder = fullfile(outFolder, record.id, levelFolderName(saTarget));
            storedFile = fullfile(runFolder, 'run_summary.json');
            if isfile(storedFile)
                row = readStoredRow(storedFile, backboneSet);  % main update: stored IDA point
                source = 'stored';
            else
                row = runOneLevel(record, saTarget, model, rom, runFolder);  % main update: new IDA point
                source = sprintf('%.0f s', row.elapsed_s);
                writeSummary(outFolder);
            end
            printRow(row, source);
            if row.failed
                break
            end
        end
    end
end

summary = writeSummary(outFolder);
printCapacities(summary);
if opts.PlotOnly || opts.Plots
    plotIda(summary, outFolder, referenceFolder, geometry);
end
fprintf('ROM IDA results: %s\n', outFolder);
end


function [ids, names] = recordCatalog()
%RECORDCATALOG  Record ids and file names shared with the reference IDA.
%
% PURPOSE     List the four IDA records once, so the runs, the plots and the
%             reference comparison use the same id -> record pairing.
% INPUTS      none.
% PROCESS     Returns two fixed lists, in the order of the reference IDA
%             (intermidiate_fidelity_ID2433_lumped_plasticity/ida_intermediate_fidelity_id2433.py).
% OUTPUTS     ids   - 1 x 4 cell of char, 'GM-A1', 'GM-A2', 'GM-B1', 'GM-B2';
%             names - 1 x 4 cell of char, the PEER file names without .AT2.
% ASSUMPTIONS Each horizontal component is an independent record (FEMA P695).
ids = {'GM-A1', 'GM-A2', 'GM-B1', 'GM-B2'};
names = {'RSN953_NORTHR_MUL009', 'RSN953_NORTHR_MUL279', ...
    'RSN900_LANDERS_YER270', 'RSN900_LANDERS_YER360'};
end


function records = readRecords(here)
%READRECORDS  The four IDA records with their files and unscaled Sa(T1).
%
% PURPOSE     Pair each record id with its AT2 file and its unscaled
%             5%-damped Sa(T1 = 1.84 s), the denominator of every scale factor.
% INPUTS      here - char, path of calibration_ROM_IDA.
% PROCESS     1) read results_response_spectrum/Sa_summary_zeta0.05.csv
%                (columns name, ..., Sa_T1.84_g), written by
%                run_response_spectrum.py;
%             2) for each record of recordCatalog, take the row whose name
%                matches and the file <project>/ground_motions/<name>.AT2
%                (the shared record folder, one level above calibration_ROM_IDA).
% OUTPUTS     records - 1 x 4 struct array with fields
%               id         - char, e.g. 'GM-A1';
%               name       - char, record name without extension;
%               file       - char, full path of the AT2 file (acceleration in g);
%               saUnscaled - double, unscaled Sa(T1) in g.
% ASSUMPTIONS The spectrum CSV has exactly one row per record name, and the
%             AT2 files are the unscaled PEER NGA-West2 downloads.
[ids, names] = recordCatalog();
spectra = readtable(fullfile(here, 'results_response_spectrum', ...
    'Sa_summary_zeta0.05.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'char');
records = struct('id', ids, 'name', names, 'file', '', 'saUnscaled', NaN);
% INPUT:      records(k).name - record name; spectra - one row per record
% OPERATION:  find the record's spectrum row and its AT2 file
% OUTPUT:     records(k).saUnscaled (g) and records(k).file (path)
% STOPS WHEN: all four records are filled
for k = 1:numel(records)
    match = strcmp(spectra.name, records(k).name);
    assert(nnz(match) == 1, 'ID2433:IdaSpectrum', ...
        'Sa_summary_zeta0.05.csv needs exactly one row for %s.', records(k).name);
    records(k).saUnscaled = spectra.('Sa_T1.84_g')(match);  % main update: Sa(T1) in g
    records(k).file = fullfile(fileparts(here), 'ground_motions', [records(k).name '.AT2']);  % shared folder
    assert(isfile(records(k).file), 'ID2433:IdaRecordFile', ...
        'Record file not found: %s', records(k).file);
end
end


function geometry = romGeometry(modelFolder, backboneSet)
%ROMGEOMETRY  Storey heights and backbone ends of the ROM, without Simulink.
%
% PURPOSE     Give the quantities needed to turn displacements into drift
%             ratios and to judge how close a storey came to its backbone end.
% INPUTS      modelFolder - char, reduced_order_model_ID2433/model_and_hysteresis_simulink;
%             backboneSet - char, 'input_data' or a folder of input_data_sets.
% PROCESS     Loads the envelope with load_backbone_ID2433 from the same folder
%             workspace_ID2433 uses for this set, and reads each storey's
%             first negative and last positive backbone displacement.
% OUTPUTS     geometry - struct with fields
%               backboneFolder  - char, folder the envelope was read from;
%               storeyHeightsMm - 1 x 5 double, storey heights (mm), storey 1 first;
%               roofHeightMm    - double, 20100 mm, base to roof;
%               negativeEnd     - 1 x 5 double, negative backbone end (mm, < 0);
%               positiveEnd     - 1 x 5 double, positive backbone end (mm, > 0).
% ASSUMPTIONS Storey heights 4.5 m (storey 1) and 3.9 m (storeys 2-5).
if strcmp(backboneSet, 'input_data')
    geometry.backboneFolder = fullfile(modelFolder, 'input_data');
else
    geometry.backboneFolder = fullfile(modelFolder, 'input_data_sets', backboneSet);
end
backbone = load_backbone_ID2433(geometry.backboneFolder);
geometry.storeyHeightsMm = [4500 3900 3900 3900 3900];
geometry.roofHeightMm = sum(geometry.storeyHeightsMm);
[geometry.negativeEnd, geometry.positiveEnd] = backboneEnds(backbone);
end


function [negativeEnd, positiveEnd] = backboneEnds(backbone)
%BACKBONEENDS  Calibrated displacement range of every storey backbone.
%
% PURPOSE     Return the two ends of each storey's backbone, the displacements
%             beyond which the ROM has no force data.
% INPUTS      backbone - 5 x 1 struct from load_backbone_ID2433: dNeg (mm,
%             ascending, ends at 0) and dPos (mm, ascending, starts at 0).
% PROCESS     negative end = dNeg(1), positive end = dPos(end) of each storey.
% OUTPUTS     negativeEnd - 1 x 5 double (mm, negative);
%             positiveEnd - 1 x 5 double (mm, positive).
% ASSUMPTIONS The same range test as story_restoring_forces_ID2433.
% INPUT:      backbone - 5 storey structs
% OPERATION:  read one storey's first dNeg and last dPos (arrayfun)
% OUTPUT:     negativeEnd, positiveEnd - 1 x 5 displacements in mm
% STOPS WHEN: all five storeys are read
negativeEnd = arrayfun(@(b) b.dNeg(1), reshape(backbone, 1, []));  % main update
positiveEnd = arrayfun(@(b) b.dPos(end), reshape(backbone, 1, []));
end


function rom = loadRomInputs(modelFolder, backboneSet, geometry)
%LOADROMINPUTS  Variables the Simulink ROM needs, built by workspace_ID2433.m.
%
% PURPOSE     Build the model inputs once, exactly as the Run-button workflow
%             does, and keep them for every IDA run.
% INPUTS      modelFolder - char, folder of workspace_ID2433.m;
%             backboneSet - char, backbone set; workspace_ID2433.m reads this
%                           variable from the workspace it runs in;
%             geometry    - struct from romGeometry.
% PROCESS     1) run workspace_ID2433.m silently (evalc) in this workspace;
%             2) copy Ts, Rs, Ms, Cs, backbone and hysteresisInitialStates;
%             3) check that it read the same backbone folder as geometry.
% OUTPUTS     rom - struct: variables (the six model variables), backboneSet,
%             backboneFolder and the geometry fields.
% ASSUMPTIONS hysteresisInitialStates is a fresh history; Simulink copies it
%             into the S-function DWork at the start of every run, so each
%             level starts from an undamaged, unloaded state.
workspaceScript = fullfile(modelFolder, 'workspace_ID2433.m'); %#ok<NASGU> used in evalc
evalc('run(workspaceScript)');
names = {'Ts', 'Rs', 'Ms', 'Cs', 'backbone', 'hysteresisInitialStates'};
% INPUT:      names - model variable names created by workspace_ID2433.m
% OPERATION:  copy one variable into rom.variables
% OUTPUT:     rom.variables - struct of the six model variables
% STOPS WHEN: all six are copied
for k = 1:numel(names)
    rom.variables.(names{k}) = eval(names{k});  % main update: one model variable
end
loadedFolder = eval('backboneFolder');
assert(strcmp(loadedFolder, geometry.backboneFolder), 'ID2433:IdaBackbone', ...
    'workspace_ID2433 read %s, expected %s.', loadedFolder, geometry.backboneFolder);
rom.backboneSet = backboneSet;
rom.backboneFolder = loadedFolder;
rom.storeyHeightsMm = geometry.storeyHeightsMm;
rom.roofHeightMm = geometry.roofHeightMm;
rom.negativeEnd = geometry.negativeEnd;
rom.positiveEnd = geometry.positiveEnd;
end


function checkModelWorkspace(model, names)
%CHECKMODELWORKSPACE  Stop if the model workspace would shadow an IDA input.
%
% PURPOSE     Guarantee that the variables set per run (record, backbone...)
%             are the ones the model actually uses.
% INPUTS      model - char, name of the loaded model;
%             names - cell of char, variables the IDA sets on each run.
% PROCESS     Lists the model-workspace variables and intersects them with
%             names; model-workspace variables take precedence over the
%             variables given to Simulink.SimulationInput.
% OUTPUTS     none; raises ID2433:IdaModelWorkspace on a clash.
% ASSUMPTIONS Each run additionally checks the ground acceleration the model
%             used against the scaled record (runOneLevel).
modelWorkspace = get_param(model, 'ModelWorkspace');
info = modelWorkspace.whos;
shadowed = intersect({info.name}, names);
assert(isempty(shadowed), 'ID2433:IdaModelWorkspace', ...
    'The model workspace of %s defines %s, which would shadow the IDA inputs.', ...
    model, strjoin(shadowed, ', '));
end


function row = runOneLevel(record, saTarget, model, rom, runFolder)
%RUNONELEVEL  One IDA point: scale the record, run the ROM, store the peaks.
%
% PURPOSE     Simulate the ROM under one record scaled to one Sa(T1) target
%             and return its peak responses and failure information.
% INPUTS      record    - struct (id, name, file, saUnscaled in g) from readRecords;
%             saTarget  - double > 0, target Sa(T1) in g;
%             model     - char, loaded Simulink model name;
%             rom       - struct from loadRomInputs;
%             runFolder - char, folder for this run's files (created here).
% PROCESS     1) SF = saTarget / record.saUnscaled; load_ground_motion_ID2433
%                returns [t, ag] with ag in mm/s^2, a zero at t = 0, the
%                record samples from t = dt;
%             2) Simulink.SimulationInput with the six model variables,
%                ag_input and the stop time, CaptureErrors 'on';
%             3) classify the end of the run (parseFailure);
%             4) check that the model's ground acceleration (absolute minus
%                relative floor acceleration) equals the scaled record;
%             5) peaks: storey extrema, drift ratios, MIDR, roof drift ratio,
%                and backbone use = extreme / backbone end of the same sign;
%             6) save response.mat, then run_summary.json (written last: its
%                presence marks the level as done).
% OUTPUTS     row - struct of scalars and char, one ida_summary.csv row:
%             gm_id, record, sa_unscaled_g, sa_target_g, scale_factor, status
%             ('completed' | 'backbone_end' | 'error'), end_time_s (s),
%             idr_storey_1_pct ... idr_storey_5_pct, midr_pct, midr_storey,
%             roof_drift_pct, failed (logical), failure_storey,
%             failure_side ('positive' | 'negative' | ''), failure_time_s (s),
%             max_range_use (-, 1 = backbone end), range_use_storey,
%             range_use_side, elapsed_s (s).
% ASSUMPTIONS The logged response of a failed run ends at the last accepted
%             step before the failing trial. An error other than
%             ID2433:BackboneRange gives status 'error'.
scaleFactor = saTarget / record.saUnscaled;
gm = load_ground_motion_ID2433(record.file, scaleFactor);

simIn = Simulink.SimulationInput(model);
names = fieldnames(rom.variables);
% INPUT:      names - the six model variable names; rom.variables - their values
% OPERATION:  add one variable to the simulation input
% OUTPUT:     simIn - SimulationInput carrying all six variables
% STOPS WHEN: all six are added
for k = 1:numel(names)
    simIn = simIn.setVariable(names{k}, rom.variables.(names{k}));  % main update
end
simIn = simIn.setVariable('ag_input', gm.ag_input);
simIn = simIn.setVariable('groundMotionEndTime', gm.end_time_s);
simIn = simIn.setModelParameter('StartTime', '0', ...
    'StopTime', num2str(gm.end_time_s, 17), 'ReturnWorkspaceOutputs', 'on', ...
    'CaptureErrors', 'on', 'SimulationMode', 'normal');
started = tic;
simOut = sim(simIn);
elapsedSeconds = toc(started);

failure = parseFailure(simOut);
assert(any(strcmp(simOut.who, 'response')), 'ID2433:IdaResponse', ...
    'No response was logged: %s', failure.message);
time = simOut.response.Time(:);
data = squeeze(simOut.response.Data);
if size(data, 1) ~= numel(time)
    data = data.';
end
assert(size(data, 2) == 20 && all(isfinite(data), 'all'), 'ID2433:IdaResponse', ...
    'Expected 20 finite response channels.');
if strcmp(failure.status, 'completed')
    assert(abs(time(end) - gm.end_time_s) < 1e-9, 'ID2433:IdaResponse', ...
        'The run reported no error but ended at %.6g s.', time(end));
end

% Ground acceleration seen by the model: channels 1-5 are absolute and 6-10
% relative floor accelerations, so channel 1 - channel 6 = ag(t). It must
% equal the scaled record (From Workspace interpolates linearly).
% INPUT:      gm.ag_input - [t (s), ag (mm/s^2)]; data(:, 1), data(:, 6) - mm/s^2
% OPERATION:  interpolate the record at every logged time and take the
%             largest difference from the model's ag (vectorised over time)
% OUTPUT:     agMismatch - mm/s^2, scalar
% STOPS WHEN: every logged time step is compared
agWanted = interp1(gm.ag_input(:, 1), gm.ag_input(:, 2), time);
agMismatch = max(abs(data(:, 1) - data(:, 6) - agWanted));  % main update
assert(agMismatch <= 1e-6 * max(abs(gm.ag_input(:, 2))), 'ID2433:IdaInput', ...
    'The model ground acceleration differs from the scaled record by %.3g mm/s^2.', ...
    agMismatch);

absoluteAcceleration = data(:, 1:5);       % mm/s^2
interstoryDisplacement = data(:, 11:15);   % mm, storey 1 first
storyRestoringForce = data(:, 16:20);      % kN
% INPUT:      interstoryDisplacement - mm, n_steps x 5
% OPERATION:  sum the five storey displacements at every time step (vectorised)
% OUTPUT:     roofDisplacement - mm, n_steps x 1
% STOPS WHEN: every time step is summed
roofDisplacement = sum(interstoryDisplacement, 2);  % main update: roof displacement

% INPUT:      interstoryDisplacement (mm, n_steps x 5), storey heights (mm),
%             backbone ends (mm, 1 x 5), roofDisplacement (mm, n_steps x 1)
% OPERATION:  per storey, signed extrema over time, peak |delta|, drift ratio
%             and backbone use of each direction (vectorised over storeys
%             and time steps)
% OUTPUT:     storeyMin, storeyMax, driftRatio, rangeUse - 1 x 5;
%             roofPeak - mm
% STOPS WHEN: every storey and time step is reduced
storeyMin = min(interstoryDisplacement, [], 1);
storeyMax = max(interstoryDisplacement, [], 1);
driftRatio = max(-storeyMin, storeyMax) ./ rom.storeyHeightsMm;  % main update: peak drift ratio
useNegative = storeyMin ./ rom.negativeEnd;   % 1 = negative backbone end
usePositive = storeyMax ./ rom.positiveEnd;   % 1 = positive backbone end
rangeUse = max(useNegative, usePositive);
roofPeak = max(abs(roofDisplacement));
[midr, midrStorey] = max(driftRatio);
[maxRangeUse, useStorey] = max(rangeUse);

row = struct();
row.gm_id = record.id;
row.record = [record.name '.AT2'];
row.sa_unscaled_g = record.saUnscaled;
row.sa_target_g = saTarget;
row.scale_factor = round(scaleFactor, 4);
row.status = failure.status;
row.end_time_s = time(end);
% INPUT:      driftRatio - 1 x 5 peak drift ratios (-)
% OPERATION:  store one storey's ratio in percent
% OUTPUT:     row.idr_storey_<n>_pct for n = 1..5
% STOPS WHEN: all five storeys are stored
for n = 1:5
    row.(sprintf('idr_storey_%d_pct', n)) = round(100 * driftRatio(n), 3);  % main update
end
row.midr_pct = round(100 * midr, 3);
row.midr_storey = midrStorey;
row.roof_drift_pct = round(100 * roofPeak / rom.roofHeightMm, 3);
row.failed = ~strcmp(failure.status, 'completed');
row.failure_storey = failure.storey;
row.failure_side = failure.side;
row.failure_time_s = failure.time_s;
row.max_range_use = round(maxRangeUse, 3);
row.range_use_storey = useStorey;
row.range_use_side = sideName(usePositive(useStorey) >= useNegative(useStorey));
row.elapsed_s = round(elapsedSeconds, 1);

% The two max(abs(...), [], 1) calls below are vectorised loops:
% INPUT:      storyRestoringForce (kN), absoluteAcceleration (mm/s^2), n_steps x 5
% OPERATION:  per storey / floor, largest absolute value over time
% OUTPUT:     two 1 x 5 peak vectors stored in details
% STOPS WHEN: every column and time step is reduced
details = struct( ...
    'backbone_set', rom.backboneSet, ...
    'backbone_folder', rom.backboneFolder, ...
    'record_file', gm.record, ...
    'record_sha256', gm.record_sha256, ...
    'record_dt_s', gm.record_dt_s, ...
    'record_npts', gm.record_npts, ...
    'record_pga_g', gm.record_pga_g, ...
    'record_end_time_s', gm.end_time_s, ...
    'samples', numel(time), ...
    'storey_min_mm', storeyMin, ...
    'storey_max_mm', storeyMax, ...
    'backbone_negative_end_mm', rom.negativeEnd, ...
    'backbone_positive_end_mm', rom.positiveEnd, ...
    'range_use_per_storey', rangeUse, ...
    'peak_abs_story_force_kN', max(abs(storyRestoringForce), [], 1), ...
    'peak_abs_floor_acceleration_mm_s2', max(abs(absoluteAcceleration), [], 1), ...
    'peak_abs_roof_displacement_mm', roofPeak, ...
    'failure_trial_displacement_mm', failure.trial_mm, ...
    'max_ground_acceleration_mismatch_mm_s2', agMismatch, ...
    'error_message', failure.message);

[~, ~] = mkdir(runFolder);
save(fullfile(runFolder, 'response.mat'), 'time', 'interstoryDisplacement', ...
    'storyRestoringForce', 'absoluteAcceleration', 'roofDisplacement', ...
    'row', 'details', '-v7');
writeJson(fullfile(runFolder, 'run_summary.json'), struct('row', row, 'details', details));
end


function failure = parseFailure(simOut)
%PARSEFAILURE  Classify how a captured simulation ended.
%
% PURPOSE     Tell a completed run from a backbone exit or another error, and
%             extract which storey left its backbone, in which direction, when.
% INPUTS      simOut - Simulink.SimulationOutput of a run with CaptureErrors 'on'.
% PROCESS     1) no ErrorMessage -> 'completed';
%             2) otherwise search the error diagnostic and its causes for
%                identifier ID2433:BackboneRange, raised by
%                story_restoring_forces_sfun_ID2433 as
%                "At t = <t> s: Storey <i> trial displacement <d> mm is outside
%                the calibrated range [<lo>, <hi>] mm.";
%             3) found -> 'backbone_end', parse t, i and d; else 'error'.
% OUTPUTS     failure - struct: status (char), storey (double, NaN if none),
%             side ('positive' | 'negative' | ''), time_s (s, NaN if none),
%             trial_mm (mm, NaN if none), message (char, '' if none).
% ASSUMPTIONS The S-function message format above is unchanged.
failure = struct('status', 'completed', 'storey', NaN, 'side', '', ...
    'time_s', NaN, 'trial_mm', NaN, 'message', '');
if isempty(simOut.ErrorMessage)
    return
end
failure.status = 'error';
failure.message = char(simOut.ErrorMessage);
info = simOut.SimulationMetadata.ExecutionInfo;
if isempty(info.ErrorDiagnostic)
    return
end
pending = {info.ErrorDiagnostic.Diagnostic};
% INPUT:      pending - diagnostics still to inspect (cell, starts with the top one)
% OPERATION:  take the first diagnostic; if it is the backbone exit, parse it,
%             otherwise queue its causes
% OUTPUT:     failure - updated when the backbone exit is found
% STOPS WHEN: the backbone exit is found or no diagnostic is left
while ~isempty(pending)
    diagnostic = pending{1};
    pending(1) = [];
    if strcmp(diagnostic.identifier, 'ID2433:BackboneRange')
        failure.status = 'backbone_end';  % main update: failure criterion met
        failure.message = char(diagnostic.message);
        tokens = regexp(failure.message, ['At t = (\S+) s: Storey (\d+) ' ...
            'trial displacement (\S+) mm'], 'tokens', 'once');
        if ~isempty(tokens)
            failure.time_s = str2double(tokens{1});
            failure.storey = str2double(tokens{2});
            failure.trial_mm = str2double(tokens{3});
            failure.side = sideName(failure.trial_mm > 0);
        end
        return
    end
    pending = [pending, reshape(diagnostic.cause, 1, [])];
end
end


function name = sideName(isPositive)
%SIDENAME  'positive' or 'negative' for a backbone direction.
%
% PURPOSE     Name a direction the same way the backbone CSV does.
% INPUTS      isPositive - logical scalar.
% PROCESS     Selects one of two words.
% OUTPUTS     name - char, 'positive' or 'negative'.
% ASSUMPTIONS none.
if isPositive
    name = 'positive';
else
    name = 'negative';
end
end


function label = storeyLabel(storey, side)
%STOREYLABEL  Short storey-and-direction label, e.g. 'S4-' or 'S1+'.
%
% PURPOSE     Compact label for printed lines and figure annotations.
% INPUTS      storey - storey number 1..5 (double, NaN if unknown);
%             side   - char, 'positive' or 'negative'.
% PROCESS     'S' + storey number + '+' or a minus sign (U+2212).
% OUTPUTS     label - char ('' when storey is NaN).
% ASSUMPTIONS none.
if isnan(storey)
    label = '';
elseif strcmp(side, 'positive')
    label = sprintf('S%d+', storey);
else
    label = sprintf('S%d%s', storey, char(8722));
end
end


function label = failureLabel(status, storey, side)
%FAILURELABEL  What ended a failed run, e.g. 'S4- end' or 'error'.
%
% PURPOSE     Annotation of a failed IDA point.
% INPUTS      status - char, run status; storey - double; side - char.
% PROCESS     Backbone exits become '<storey label> end'; any other status
%             is returned as it is.
% OUTPUTS     label - char.
% ASSUMPTIONS none.
if strcmp(status, 'backbone_end') && ~isnan(storey)
    label = [storeyLabel(storey, side) ' end'];
else
    label = status;
end
end


function name = levelFolderName(saTarget)
%LEVELFOLDERNAME  Folder name of one Sa level, e.g. 0.05 g -> 'Sa_0p05g'.
%
% PURPOSE     Same run-folder names as the reference IDA.
% INPUTS      saTarget - double, Sa in g.
% PROCESS     Two decimals, '.' replaced by 'p'.
% OUTPUTS     name - char.
% ASSUMPTIONS Levels differ by at least 0.01 g.
name = strrep(sprintf('Sa_%.2fg', saTarget), '.', 'p');
end


function writeJson(file, value)
%WRITEJSON  Write a struct as pretty-printed JSON, replacing the file at once.
%
% PURPOSE     Store a run summary so that a reader never sees half a file.
% INPUTS      file  - char, destination path;
%             value - struct to encode.
% PROCESS     jsonencode (NaN -> null), write to <file>.tmp, then move it
%             over file; the move is retried briefly in case another MATLAB
%             session is reading the old file at that instant.
% OUTPUTS     none (writes file).
% ASSUMPTIONS The folder exists.
temporary = [file '.tmp'];
fid = fopen(temporary, 'w');
assert(fid > 0, 'ID2433:IdaWrite', 'Could not write %s.', temporary);
fprintf(fid, '%s\n', jsonencode(value, 'PrettyPrint', true));
fclose(fid);
moved = false;
attempt = 0;
% INPUT:      temporary - finished JSON file; file - destination
% OPERATION:  try once to move temporary over file, wait 0.5 s if refused
% OUTPUT:     moved - true once file holds the new JSON
% STOPS WHEN: the move succeeds, or after 10 attempts (then an error)
while ~moved
    attempt = attempt + 1;
    moved = movefile(temporary, file, 'f');  % main update: file replaced
    if ~moved
        assert(attempt < 10, 'ID2433:IdaWrite', 'Could not replace %s.', file);
        pause(0.5);
    end
end
end


function row = readStoredRow(file, backboneSet)
%READSTOREDROW  The ida_summary row of a run that is already on disk.
%
% PURPOSE     Resume an interrupted IDA without rerunning finished levels.
% INPUTS      file        - char, path of a run_summary.json;
%             backboneSet - char, backbone set of the current IDA.
% PROCESS     Decodes the JSON, stops if the stored run used another backbone
%             set, and restores JSON nulls to NaN (normalizeRow).
% OUTPUTS     row - struct, as returned by runOneLevel.
% ASSUMPTIONS The file was written by runOneLevel.
stored = jsondecode(fileread(file));
assert(strcmp(stored.details.backbone_set, backboneSet), 'ID2433:IdaResume', ...
    ['%s was run with backbone set "%s", not "%s". ' ...
    'Use another OutFolder for this set.'], file, stored.details.backbone_set, backboneSet);
row = normalizeRow(stored.row);
end


function row = normalizeRow(row)
%NORMALIZEROW  Turn the empty values JSON gives for NaN back into NaN.
%
% PURPOSE     Make decoded rows identical in type to freshly computed ones.
% INPUTS      row - struct decoded by jsondecode.
% PROCESS     Every empty non-char field (a JSON null) becomes NaN.
% OUTPUTS     row - struct.
% ASSUMPTIONS Empty char fields ('') are genuine empty text and are kept.
fields = fieldnames(row);
% INPUT:      fields - field names of row
% OPERATION:  replace one empty numeric field by NaN
% OUTPUT:     row with no empty numeric fields
% STOPS WHEN: every field is checked
for k = 1:numel(fields)
    if isempty(row.(fields{k})) && ~ischar(row.(fields{k}))
        row.(fields{k}) = NaN;  % main update: null -> NaN
    end
end
end


function summary = writeSummary(outFolder)
%WRITESUMMARY  Rebuild ida_summary.csv from every stored run.
%
% PURPOSE     Keep one table of all IDA points, also when several MATLAB
%             sessions run different records into the same folder.
% INPUTS      outFolder - char, IDA results folder.
% PROCESS     1) find <outFolder>/GM-*/Sa_*g/run_summary.json;
%             2) decode each row (a file being replaced at that moment is
%                skipped with a warning; the next rebuild includes it);
%             3) sort by record and Sa, write ida_summary.csv (a write
%                failure, e.g. the file open in Excel, only warns).
% OUTPUTS     summary - table, one row per run (empty table if none).
% ASSUMPTIONS All rows have the fields written by runOneLevel.
files = dir(fullfile(outFolder, 'GM-*', 'Sa_*g', 'run_summary.json'));
rows = cell(numel(files), 1);
% INPUT:      files - run_summary.json files found
% OPERATION:  decode one file's row
% OUTPUT:     rows - cell of row structs (empty where unreadable)
% STOPS WHEN: every file is read
for k = 1:numel(files)
    try
        stored = jsondecode(fileread(fullfile(files(k).folder, files(k).name)));
        rows{k} = normalizeRow(stored.row);  % main update: one IDA point
    catch exception
        warning('ID2433:IdaSummary', 'Skipped %s (%s).', ...
            fullfile(files(k).folder, files(k).name), exception.message);
    end
end
% INPUT:      rows - cell of row structs, some empty (unreadable files)
% OPERATION:  test one cell for emptiness (cellfun)
% OUTPUT:     rows - readable rows only
% STOPS WHEN: every cell is tested
rows = rows(~cellfun(@isempty, rows));  % main update: drop unreadable files
if isempty(rows)
    summary = table();
    return
end
summary = struct2table(vertcat(rows{:}), 'AsArray', true);
summary = sortrows(summary, {'gm_id', 'sa_target_g'});
try
    writetable(summary, fullfile(outFolder, 'ida_summary.csv'));
catch exception
    warning('ID2433:IdaSummary', ['ida_summary.csv not written (%s); ' ...
        'the next run or ''PlotOnly'' rewrites it.'], exception.message);
end
end


function printRow(row, source)
%PRINTROW  One progress line per IDA point.
%
% PURPOSE     Log the result of a level as it finishes.
% INPUTS      row    - struct from runOneLevel or readStoredRow;
%             source - char, run time or 'stored'.
% PROCESS     Formats Sa, scale factor, status, MIDR, roof drift and the
%             largest backbone use; adds what ended a failed run.
% OUTPUTS     none (prints to the command window).
% ASSUMPTIONS none.
message = sprintf(['%s Sa = %.2f g (SF %.2f): %s, MIDR = %.2f%% (storey %d), ' ...
    'roof = %.2f%%, backbone use %.2f (%s)'], row.gm_id, row.sa_target_g, ...
    row.scale_factor, row.status, row.midr_pct, row.midr_storey, ...
    row.roof_drift_pct, row.max_range_use, ...
    storeyLabel(row.range_use_storey, row.range_use_side));
if strcmp(row.status, 'backbone_end')
    message = sprintf('%s -> %s reached at t = %.2f s', message, ...
        failureLabel(row.status, row.failure_storey, row.failure_side), ...
        row.failure_time_s);
end
fprintf('%s [%s]\n', message, source);
end


function printCapacities(summary)
%PRINTCAPACITIES  Last completed and failing Sa of every record.
%
% PURPOSE     Close the log with each record's ROM capacity.
% INPUTS      summary - table from writeSummary.
% PROCESS     Per record: largest completed Sa, first failed Sa and what
%             ended that run.
% OUTPUTS     none (prints).
% ASSUMPTIONS Runs above the first failure are not analysed.
if isempty(summary)
    return
end
ids = unique(summary.gm_id, 'stable');
fprintf('\nROM capacity per record (failure = a storey reaches its backbone end):\n');
% INPUT:      ids - record ids present in summary
% OPERATION:  print one record's last completed and first failed level
% OUTPUT:     one printed line per record
% STOPS WHEN: every record is printed
for k = 1:numel(ids)
    runs = summary(strcmp(summary.gm_id, ids{k}), :);
    lastCompleted = max([runs.sa_target_g(~runs.failed); NaN]);
    failedRow = find(runs.failed, 1);
    if isempty(failedRow)
        fprintf('  %s: no failure up to %.2f g\n', ids{k}, max(runs.sa_target_g));
    else
        fprintf('  %s: last completed %.2f g, failed at %.2f g (%s)\n', ids{k}, ...
            lastCompleted, runs.sa_target_g(failedRow), ...
            failureLabel(runs.status{failedRow}, runs.failure_storey(failedRow), ...
            runs.failure_side{failedRow}));  % main update: one record's capacity
    end
end
end


function reference = readReference(referenceFolder, geometry)
%READREFERENCE  Reference (OpenSees) IDA curves and where they leave the ROM range.
%
% PURPOSE     Load the intermediate-fidelity IDA for the comparison plots, and
%             find, per record, the first Sa at which the reference itself
%             drives a storey beyond the corresponding ROM backbone end.
% INPUTS      referenceFolder - char, intermidiate_fidelity_ID2433_lumped_plasticity/ida_results;
%             geometry        - struct from romGeometry (backbone ends, mm).
% PROCESS     1) read ida_summary.csv; keep completed runs for the curves;
%                the first non-converged level is the collapse Sa;
%             2) for each completed level, in increasing Sa, read
%                <GM>/Sa_<x>g/interstorey_drift_vs_time.csv, subtract the
%                t = 0 (gravity) drifts, and compare each storey's signed
%                extrema with the ROM backbone ends; the first level with any
%                storey beyond its end is the "exit" level.
% OUTPUTS     reference - struct array, one element per record: id (char),
%             sa_target_g, midr_pct, roof_drift_pct (column vectors of the
%             completed runs), collapse_sa_g (NaN if none), exit_sa_g,
%             exit_midr_pct (NaN if none) and exit_label (char, e.g. 'S4-').
%             Empty when the reference IDA is missing.
% ASSUMPTIONS The reference drifts are along the column line the ROM
%             backbones were extracted from, as in its IDA driver. Drifts of
%             non-converged runs are meaningless and are not used.
reference = struct('id', {}, 'sa_target_g', {}, 'midr_pct', {}, ...
    'roof_drift_pct', {}, 'collapse_sa_g', {}, 'exit_sa_g', {}, ...
    'exit_midr_pct', {}, 'exit_label', {});
summaryFile = fullfile(referenceFolder, 'ida_summary.csv');
if ~isfile(summaryFile)
    warning('ID2433:IdaReference', 'No reference IDA at %s.', summaryFile);
    return
end
runsAll = readtable(summaryFile, 'TextType', 'char');
ids = unique(runsAll.gm_id, 'stable');
% INPUT:      n = 1..5, storey numbers
% OPERATION:  build one storey's column name of the reference drift CSV (arrayfun)
% OUTPUT:     driftColumns - 1 x 5 cell of char
% STOPS WHEN: n reaches 5
driftColumns = arrayfun(@(n) sprintf('storey_%d_drift_mm', n), 1:5, ...
    'UniformOutput', false);  % main update: column names
% INPUT:      ids - reference record ids
% OPERATION:  collect one record's curve, collapse level and exit level
% OUTPUT:     reference - one element per record
% STOPS WHEN: every record is processed
for k = 1:numel(ids)
    runs = sortrows(runsAll(strcmp(runsAll.gm_id, ids{k}), :), 'sa_target_g');
    completed = strcmp(runs.status, 'completed');
    entry = struct('id', ids{k}, 'sa_target_g', runs.sa_target_g(completed), ...
        'midr_pct', runs.midr_pct(completed), ...
        'roof_drift_pct', runs.roof_drift_pct(completed), ...
        'collapse_sa_g', NaN, 'exit_sa_g', NaN, 'exit_midr_pct', NaN, ...
        'exit_label', '');
    firstCollapse = find(~completed, 1);
    if ~isempty(firstCollapse)
        entry.collapse_sa_g = runs.sa_target_g(firstCollapse);
    end
    % INPUT:      entry.sa_target_g - completed levels (g), increasing
    % OPERATION:  read one level's drift history and test it against the
    %             ROM backbone ends
    % OUTPUT:     entry.exit_* - set at the first level beyond a ROM end
    % STOPS WHEN: an exit is found or every completed level is checked
    for level = 1:numel(entry.sa_target_g)
        historyFile = fullfile(referenceFolder, ids{k}, ...
            levelFolderName(entry.sa_target_g(level)), 'interstorey_drift_vs_time.csv');
        if ~isfile(historyFile)
            continue
        end
        history = readtable(historyFile, 'VariableNamingRule', 'preserve');
        % INPUT:      history - drifts in mm, n_steps x 5; ROM ends in mm, 1 x 5
        % OPERATION:  drift from gravity, then per storey signed extrema over
        %             time divided by the ROM end of the same sign (vectorised)
        % OUTPUT:     useNegative, usePositive - 1 x 5 (1 = at the ROM end)
        % STOPS WHEN: every storey and time step is reduced
        drift = history{:, driftColumns} - history{1, driftColumns};  % mm, from gravity
        useNegative = min(drift, [], 1) ./ geometry.negativeEnd;
        usePositive = max(drift, [], 1) ./ geometry.positiveEnd;
        [use, storey] = max(max(useNegative, usePositive));
        if use > 1
            entry.exit_sa_g = entry.sa_target_g(level);  % main update: exit level
            entry.exit_midr_pct = entry.midr_pct(level);
            entry.exit_label = storeyLabel(storey, ...
                sideName(usePositive(storey) >= useNegative(storey)));
            break
        end
    end
    reference(end + 1) = entry;  % main update: one record
end
end


function colors = vizColors()
%VIZCOLORS  Colours of the IDA figures.
%
% PURPOSE     One place for series, status and ink colours.
% INPUTS      none.
% PROCESS     Hex values converted to RGB in [0, 1]: categorical slots 1-4
%             (blue, orange, aqua, yellow) in a fixed order, one per record;
%             'critical' for stopped runs; ink and grid greys.
% OUTPUTS     colors - struct: series (4 x 3), critical, inkPrimary,
%             inkSecondary, muted, grid (1 x 3 each).
% ASSUMPTIONS A record keeps its colour in every figure.
hex = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
% INPUT:      four hex strings
% OPERATION:  convert one hex colour to RGB (cellfun)
% OUTPUT:     colors.series - 4 x 3 RGB in [0, 1]
% STOPS WHEN: all four are converted
colors.series = cell2mat(cellfun(hex, {'#2a78d6'; '#eb6834'; '#1baf7a'; '#eda100'}, ...
    'UniformOutput', false));  % main update: series colours
colors.critical = hex('#d03b3b');
colors.inkPrimary = hex('#0b0b0b');
colors.inkSecondary = hex('#52514e');
colors.muted = hex('#898781');
colors.grid = hex('#e1e0d9');
end


function styleAxes(ax, colors)
%STYLEAXES  Recessive grid and axes for one IDA panel.
%
% PURPOSE     Common look: solid hairline grid, muted axes, no box.
% INPUTS      ax - axes handle; colors - struct from vizColors.
% PROCESS     Sets hold, grid and axis colours.
% OUTPUTS     none (modifies ax).
% ASSUMPTIONS none.
hold(ax, 'on');
box(ax, 'off');
grid(ax, 'on');
ax.GridColor = colors.grid;
ax.GridAlpha = 1;
ax.XColor = colors.muted;
ax.YColor = colors.muted;
ax.FontSize = 9;
ax.TickDir = 'out';
end


function handle = drawRomCurve(ax, runs, column, color, marker, colors)
%DRAWROMCURVE  One record's ROM IDA curve with its stopped run marked.
%
% PURPOSE     Plot a response column against Sa(T1) and mark the run that
%             reached a backbone end.
% INPUTS      ax     - axes handle;
%             runs   - ida_summary rows of one record (table);
%             column - char, x column in percent, e.g. 'midr_pct';
%             color  - 1 x 3 RGB of the record; marker - char marker shape;
%             colors - struct from vizColors.
% PROCESS     Completed runs: solid line and markers. Failed run: dotted
%             link from the last completed point and a red cross. What ended
%             the run is written in the legend or panel note (romStopText),
%             not beside the cross, where the curve ends crowd together.
% OUTPUTS     handle - line of the completed runs (for the legend).
% ASSUMPTIONS The failed run is the last row (the IDA stops there); its x
%             value is the response at termination.
runs = sortrows(runs, 'sa_target_g');
done = ~runs.failed;
x = runs.(column);
y = runs.sa_target_g;
handle = plot(ax, x(done), y(done), '-', 'Color', color, 'LineWidth', 1.5, ...
    'Marker', marker, 'MarkerSize', 5, 'MarkerFaceColor', color, ...
    'MarkerEdgeColor', 'w');
stopped = find(~done, 1);
if isempty(stopped)
    return
end
last = find(done, 1, 'last');
if ~isempty(last)
    plot(ax, [x(last) x(stopped)], [y(last) y(stopped)], ':', 'Color', color, ...
        'LineWidth', 1.2);
end
plot(ax, x(stopped), y(stopped), 'x', 'Color', colors.critical, ...
    'MarkerSize', 10, 'LineWidth', 1.8);
end


function message = romStopText(runs)
%ROMSTOPTEXT  Where one record's ROM IDA stopped, e.g. 'stopped at 0.45 g (S3+ end)'.
%
% PURPOSE     Short text for legends and panel notes.
% INPUTS      runs - ida_summary rows of one record (table).
% PROCESS     First failed level and what ended it (failureLabel); without a
%             failure, the highest level run.
% OUTPUTS     message - char.
% ASSUMPTIONS Levels above the first failure are not analysed.
stopped = find(runs.failed, 1);
if isempty(stopped)
    message = sprintf('no stop up to %.2f g', max(runs.sa_target_g));
else
    message = sprintf('stopped at %.2f g (%s)', runs.sa_target_g(stopped), ...
        failureLabel(runs.status{stopped}, runs.failure_storey(stopped), ...
        runs.failure_side{stopped}));
end
end


function plotIda(summary, outFolder, referenceFolder, geometry)
%PLOTIDA  Save the ROM IDA figure and the two ROM-versus-reference figures.
%
% PURPOSE     Show the IDA curves (response on x, Sa(T1) on y).
% INPUTS      summary         - table from writeSummary;
%             outFolder       - char, where the PNGs go;
%             referenceFolder - char, reference IDA results;
%             geometry        - struct from romGeometry.
% PROCESS     1) midr_vs_sa_rom.png: all records on one axes, with the
%                smallest backbone end over all storeys as a drift line;
%             2) midr_vs_sa_rom_vs_reference.png and
%                roof_drift_vs_sa_rom_vs_reference.png (plotComparison).
% OUTPUTS     none (writes three PNGs at 200 dpi).
% ASSUMPTIONS Records keep a fixed colour and marker (recordCatalog order).
if isempty(summary)
    warning('ID2433:IdaPlot', 'No stored runs to plot.');
    return
end
colors = vizColors();
ids = recordCatalog();
markers = {'o', 's', '^', 'd'};
reference = readReference(referenceFolder, geometry);

% Smallest backbone end over all storeys and both directions, in % drift.
% INPUT:      backbone ends (mm, 1 x 5 each) and storey heights (mm)
% OPERATION:  end / height for every storey and direction (vectorised)
% OUTPUT:     endPct - smallest end drift (%); endLabel - its storey and side
% STOPS WHEN: all ten ends are compared
endDrift = 100 * [-geometry.negativeEnd, geometry.positiveEnd] ./ ...
    [geometry.storeyHeightsMm, geometry.storeyHeightsMm];  % main update
[endPct, endIndex] = min(endDrift);
endLabel = storeyLabel(mod(endIndex - 1, 5) + 1, sideName(endIndex > 5));

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 620]);
ax = axes(fig);
styleAxes(ax, colors);
handles = gobjects(0);
labels = {};
% INPUT:      ids - record ids in fixed order; summary rows of each
% OPERATION:  draw one record's ROM curve
% OUTPUT:     handles, labels - legend entries
% STOPS WHEN: every record is drawn
for k = 1:numel(ids)
    runs = summary(strcmp(summary.gm_id, ids{k}), :);
    if isempty(runs)
        continue
    end
    handles(end + 1) = drawRomCurve(ax, runs, 'midr_pct', colors.series(k, :), ...
        markers{k}, colors);  %#ok<AGROW> main update: one curve
    labels{end + 1} = sprintf('%s: %s', ids{k}, romStopText(runs)); %#ok<AGROW>
end
xline(ax, endPct, '--', sprintf('smallest backbone end: %s, %.1f%%', endLabel, endPct), ...
    'Color', colors.muted, 'LineWidth', 1, 'FontSize', 8, ...
    'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'left');
handles(end + 1) = plot(ax, NaN, NaN, 'x', 'Color', colors.critical, ...
    'MarkerSize', 10, 'LineWidth', 1.8);
labels{end + 1} = 'run stopped: a storey reached its backbone end';
legend(ax, handles, labels, 'Location', 'northwest', 'Box', 'off', ...
    'TextColor', colors.inkSecondary, 'FontSize', 8);
xlim(ax, [0, max(ceil(max(summary.midr_pct) + 0.5), endPct + 1)]);
ylim(ax, [0, max(summary.sa_target_g) + 0.05]);
xlabel(ax, 'MIDR, maximum interstorey drift ratio (%)', 'Color', colors.inkSecondary);
ylabel(ax, 'S_a(T_1 = 1.84 s, 5%) (g)', 'Color', colors.inkSecondary);
title(ax, 'ID2433 ROM IDA', 'Color', colors.inkPrimary);
exportgraphics(fig, fullfile(outFolder, 'midr_vs_sa_rom.png'), 'Resolution', 200);
close(fig);

plotComparison(summary, reference, colors, markers, 'midr_pct', ...
    'MIDR, maximum interstorey drift ratio (%)', true, ...
    fullfile(outFolder, 'midr_vs_sa_rom_vs_reference.png'));
plotComparison(summary, reference, colors, markers, 'roof_drift_pct', ...
    'Peak roof drift ratio (%)', false, ...
    fullfile(outFolder, 'roof_drift_vs_sa_rom_vs_reference.png'));
end


function plotComparison(summary, reference, colors, markers, column, xLabelText, ...
    showExit, file)
%PLOTCOMPARISON  ROM against reference IDA curves, one panel per record.
%
% PURPOSE     Compare the two models record by record for one response.
% INPUTS      summary    - table from writeSummary (ROM);
%             reference  - struct array from readReference (may be empty);
%             colors     - struct from vizColors; markers - 1 x 4 cell;
%             column     - char, 'midr_pct' or 'roof_drift_pct';
%             xLabelText - char, x-axis label;
%             showExit   - logical, mark where the reference first passes a
%                          ROM backbone end (meaningful for drifts only);
%             file       - char, PNG path.
% PROCESS     2 x 2 tiles in recordCatalog order. Reference: dashed grey
%             curve of the converged runs, dotted horizontal line at its
%             collapse (non-converged) Sa, open diamond at its exit level.
%             ROM: drawRomCurve. A note in the empty upper-left corner of
%             each panel gives the three Sa levels (ROM stop, reference
%             exit, reference collapse). Shared axis limits and one legend.
% OUTPUTS     none (writes file at 200 dpi).
% ASSUMPTIONS The x value of a stopped ROM run is censored (see drawRomCurve).
[ids, names] = recordCatalog();
xValues = summary.(column);
yValues = summary.sa_target_g;
% INPUT:      reference - one element per record
% OPERATION:  append one record's converged x values and its collapse Sa
% OUTPUT:     xValues, yValues - every value the panels must show
% STOPS WHEN: every reference record is added
for k = 1:numel(reference)
    xValues = [xValues; reference(k).(column)]; %#ok<AGROW> main update
    yValues = [yValues; reference(k).sa_target_g; reference(k).collapse_sa_g]; %#ok<AGROW>
end
xMax = ceil(max(xValues) + 0.5);
yMax = max(yValues, [], 'omitnan') + 0.1;

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1150 860]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% INPUT:      ids - record ids in fixed order
% OPERATION:  draw one record's panel: reference curve, collapse line,
%             exit marker and ROM curve
% OUTPUT:     four panels in layout
% STOPS WHEN: all four panels are drawn
for k = 1:numel(ids)
    ax = nexttile(layout);
    styleAxes(ax, colors);
    ref = reference(strcmp({reference.id}, ids{k}));
    note = {};
    runs = summary(strcmp(summary.gm_id, ids{k}), :);
    if ~isempty(runs)
        note{end + 1} = ['ROM ' romStopText(runs)]; %#ok<AGROW>
    end
    if ~isempty(ref)
        plot(ax, ref.(column), ref.sa_target_g, '--', 'Color', colors.inkSecondary, ...
            'LineWidth', 1.2, 'Marker', '.', 'MarkerSize', 10);
        if ~isnan(ref.exit_sa_g)
            note{end + 1} = sprintf('reference passes the ROM %s end at %.2f g', ...
                ref.exit_label, ref.exit_sa_g); %#ok<AGROW>
            if showExit
                plot(ax, ref.exit_midr_pct, ref.exit_sa_g, 'd', 'MarkerSize', 8, ...
                    'Color', colors.inkPrimary, 'LineWidth', 1.2);
            end
        end
        if ~isnan(ref.collapse_sa_g)
            plot(ax, [ref.(column)(end), xMax], ref.collapse_sa_g * [1 1], ':', ...
                'Color', colors.inkSecondary, 'LineWidth', 1.2);
            note{end + 1} = sprintf('reference collapses at %.2f g', ...
                ref.collapse_sa_g); %#ok<AGROW>
        end
    end
    if ~isempty(runs)
        drawRomCurve(ax, runs, column, colors.series(k, :), markers{k}, colors); % main update
    end
    xlim(ax, [0, xMax]);
    ylim(ax, [0, yMax]);
    noteText = text(ax, 0, 0, note, 'Units', 'normalized', 'FontSize', 8, ...
        'Color', colors.inkSecondary, 'VerticalAlignment', 'top', ...
        'HorizontalAlignment', 'left');
    noteText.Position = [0.03, 0.97, 0];   % upper-left corner, axes units
    title(ax, sprintf('%s  %s', ids{k}, names{k}), 'Interpreter', 'none', ...
        'Color', colors.inkPrimary, 'FontWeight', 'normal');
end
legendAxes = nexttile(layout, 1);
entries = [ ...
    plot(legendAxes, NaN, NaN, '-o', 'Color', colors.inkPrimary, 'LineWidth', 1.5, ...
        'MarkerSize', 5, 'MarkerFaceColor', colors.inkPrimary, 'MarkerEdgeColor', 'w'), ...
    plot(legendAxes, NaN, NaN, '--', 'Color', colors.inkSecondary, 'LineWidth', 1.2, ...
        'Marker', '.', 'MarkerSize', 10), ...
    plot(legendAxes, NaN, NaN, 'x', 'Color', colors.critical, 'MarkerSize', 10, ...
        'LineWidth', 1.8), ...
    plot(legendAxes, NaN, NaN, ':', 'Color', colors.inkSecondary, 'LineWidth', 1.2)];
entryLabels = {'ROM (Simulink), colour per record', ...
    'Reference (OpenSees), converged runs', ...
    'ROM stopped: a storey reached its backbone end', ...
    'Reference collapse (non-converged)'};
if showExit
    entries(end + 1) = plot(legendAxes, NaN, NaN, 'd', 'MarkerSize', 8, ...
        'Color', colors.inkPrimary, 'LineWidth', 1.2);
    entryLabels{end + 1} = 'Reference first passes a ROM backbone end';
end
lgd = legend(legendAxes, entries, entryLabels, 'Box', 'off', ...
    'TextColor', colors.inkSecondary, 'FontSize', 8, 'NumColumns', 3);
lgd.Layout.Tile = 'south';
xlabel(layout, xLabelText, 'Color', colors.inkSecondary);
ylabel(layout, 'S_a(T_1 = 1.84 s, 5%) (g)', 'Color', colors.inkSecondary);
title(layout, 'ID2433 IDA: ROM against the intermediate-fidelity reference', ...
    'Color', colors.inkPrimary);
exportgraphics(fig, file, 'Resolution', 200);
close(fig);
end
