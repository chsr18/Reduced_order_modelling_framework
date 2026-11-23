%% Load the ground-motion excitation for the From Workspace block.
% Run this script before simulation. Acceleration output is in mm/s^2.
% Default: El Centro N-S (Building ID2433/ground_motions/elCentro.at2) at scale 1.
% For another record or intensity, either set groundMotionFile /
% groundMotionScale in the Command Window before running this script (both
% stay set until you clear them), or uncomment one record line below. Every
% project record is in the shared Building ID2433/ground_motions/ (PEER AT2, in g):
% Shared record folder of the project (three levels up from this script).
groundMotionFolder = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), ...
    'ground_motions');
% groundMotionFile  = fullfile(groundMotionFolder, 'RSN900_LANDERS_YER270.AT2');
% groundMotionFile  = fullfile(groundMotionFolder, 'RSN900_LANDERS_YER360.AT2');
% groundMotionFile  = fullfile(groundMotionFolder, 'RSN953_NORTHR_MUL009.AT2');
% groundMotionFile  = fullfile(groundMotionFolder, 'RSN953_NORTHR_MUL279.AT2');
% groundMotionScale = 1.0;                              % multiplier
addpath(fileparts(mfilename('fullpath')));
if ~exist('groundMotionFile', 'var') || isempty(groundMotionFile)
    groundMotionFile = fullfile(groundMotionFolder, 'elCentro.at2');
end
if ~exist('groundMotionScale', 'var') || isempty(groundMotionScale)
    groundMotionScale = 1.0; % Multiplier of the original record.
end
% Zero at t = 0, then the original first sample at t = DT, as in the
% intermediate-fidelity UniformExcitation time series.
groundMotion = load_ground_motion_ID2433(groundMotionFile, groundMotionScale);
% First column: time (s). Second column: acceleration (mm/s^2).
ag_input = groundMotion.ag_input;
groundMotionEndTime = groundMotion.end_time_s;
fprintf('%s: %d original samples + initial zero, dt = %.4g s, end = %.2f s, scale = %g\n', ...
    groundMotion.record_name, groundMotion.record_npts, ...
    groundMotion.record_dt_s, groundMotionEndTime, groundMotion.scale_factor);
