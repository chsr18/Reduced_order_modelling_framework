%% ID2433 model parameters and initial hysteresis states
addpath(fileparts(mfilename('fullpath')));
% Parameters of the model
Ts = [ 1  0  0  0  0;
      -1  1  0  0  0;
       0 -1  1  0  0;
       0  0 -1  1  0;
       0  0  0 -1  1 ];

Rs = ones(5,1);

mode_disp_of_each_floor = [0.0, 0.28719683044215755, ...
    0.5968428503937552, 0.873590202676474, ...
    1.1087369305572676, 1.2445449715120325];

omegaHF1 = 3.421;    % rad/s: fundamental HF-model frequency

mass_of_each_floor = [0.259954968, 0.258357112, ...
    0.258357112, 0.256791744, 0.256791744];
m = mass_of_each_floor(:);
Ms = diag(m);

% Calculate Kl only from Ks*phi = omegaHF1^2*Ms*phi
phi = mode_disp_of_each_floor(2:end).';
phiBelow = [0; phi(1:end-1)];

Kl = zeros(5,1);
for i = 1:5
    Kl(i) = omegaHF1^2 * sum(m(i:5).*phi(i:5)) / ...
            (phi(i) - phiBelow(i));
end

% Reference linear stiffness matrix used only to define Rayleigh damping.
% The NLTHA restoring force is Ts'*Fstory; do not also add Ks*x.
Ks = Ts' * diag(Kl) * Ts;

% Rayleigh damping matrix: Cs = alphaM*Ms + betaK*Ks
[~,D] = eig(Ks,Ms);
omega = sort(sqrt(diag(D)));

omega1 = omega(1);
omega2 = omega(2);

zeta1 = 0.05;
zeta2 = 0.05;

alphaM = 2*omega1*omega2*(zeta1*omega2 - zeta2*omega1) / ...
         (omega2^2 - omega1^2);

betaK = 2*(zeta2*omega2 - zeta1*omega1) / ...
        (omega2^2 - omega1^2);

Cs = alphaM*Ms + betaK*Ks;

zeta_modes = 0.5*(alphaM./omega + betaK*omega);

% Keep only variables required by the Simulink model.
clear mode_disp_of_each_floor omegaHF1 ...
      mass_of_each_floor m phi phiBelow i ...
      D omega omega1 omega2 ...
      zeta1 zeta2 alphaM betaK zeta_modes
% Backbone input.  Set backboneSet before running this script to switch:
%   'input_data'                               active input (default); this IS the
%                                              hybrid_height_s123_frame_modal_s45 set:
%                                              Stories 1-3 height, 4-5 frame-model modal
%                                              storey-targeted runs (same rows as
%                                              storey_targeted_patterns S4-5 since
%                                              2026-10-14). The duplicate copy that used to
%                                              sit in input_data_sets was removed on
%                                              2026-10-07 (see archive/removed_20261007).
%   'height_cyclic_story5_pushover_extension'  height, Story 5 pushover extension
%   'height_cyclic_only'                       height-pattern cyclic only
%   'storey_targeted_patterns'                 every story from its own frame-model SRSS
%                                              modal pattern, 8 % drift protocol (Oct 14)
% All modal patterns come from the OpenSees frame model's modes; the older
% shear-model-pattern set was deleted on 2026-10-14.
% Each set folder in input_data_sets has its own yield_points.csv.
if ~exist('backboneSet', 'var') || isempty(backboneSet)
    backboneSet = 'input_data';
end
if strcmp(backboneSet, 'input_data')
    backboneFolder = fullfile(fileparts(mfilename('fullpath')), 'input_data');
else
    backboneFolder = fullfile(fileparts(mfilename('fullpath')), ...
        'input_data_sets', backboneSet);
end
assert(isfile(fullfile(backboneFolder, 'envelope_points_all_roof_drifts.csv')), ...
    'Backbone set not found: %s', backboneFolder);
backbone = load_backbone_ID2433(backboneFolder);
fprintf('Loaded backbone set "%s" from: %s\n', backboneSet, backboneFolder);

% Dynamic-validation diagnostic only: the actual hysteresis initial
% tangents come from the supplied backbone, not from Kl. Do not modify the
% constitutive law or add this matrix as a parallel restoring spring.
backboneInitialTangents = reshape([backbone.kUnload], [], 1);
backboneInitialStiffnessMatrix = ...
    Ts' * diag(backboneInitialTangents) * Ts;
backboneCircularFrequencies = sort(sqrt(eig( ...
    backboneInitialStiffnessMatrix, Ms)));
fprintf(['Dynamic validation: omega1 from Kl = %.3f rad/s; ' ...
    'omega1 from backbone initial tangents = %.3f rad/s.\n'], ...
    sqrt(min(eig(Ks, Ms))), backboneCircularFrequencies(1));

% Independent initial history for each storey (state schema version 2).
% Feed these into the solver/block's committed state at the start of a run.
hysteresisInitialStates = repmat( ...
    peak_oriented_initial_state_ID2433(), numel(backbone), 1);
% Create and display a backbone-points table for every storey.
backbonePointTables = cell(numel(backbone), 1);

for s = 1:numel(backbone)
    displacement = [backbone(s).dNeg; backbone(s).dPos(2:end)];
    restoringForce = [backbone(s).FNeg; backbone(s).FPos(2:end)];

    branch = [repmat("Negative", numel(backbone(s).dNeg) - 1, 1); ...
              "Origin"; ...
              repmat("Positive", numel(backbone(s).dPos) - 1, 1)];
    storey = repmat(s, numel(displacement), 1);

    backbonePointTables{s} = table( ...
        storey, branch, displacement, restoringForce, ...
        'VariableNames', {'Storey', 'Branch', ...
        'Displacement_mm', 'RestoringForce'});

    fprintf('\nBackbone points for Storey %d:\n', s)
    disp(backbonePointTables{s})
end

% Combined table for convenient viewing and filtering in MATLAB.
allBackbonePoints = vertcat(backbonePointTables{:});
if usejava('desktop')
    openvar('allBackbonePoints')
end
