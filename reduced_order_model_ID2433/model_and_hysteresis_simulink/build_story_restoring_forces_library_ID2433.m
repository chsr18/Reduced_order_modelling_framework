function libraryFile = build_story_restoring_forces_library_ID2433()
% Build a copyable subsystem without modifying any user-assembled model.

folder = fileparts(mfilename('fullpath'));
library = 'story_restoring_forces_library_ID2433';
libraryFile = fullfile(folder, [library '.slx']);

if bdIsLoaded(library)
    close_system(library, 0);
end
if isfile(libraryFile)
    error('ID2433:LibraryExists', ...
        'Refusing to overwrite the existing library: %s', libraryFile);
end

% Simulink validates dialog-parameter expressions while the library is
% assembled. Supply temporary base values only when the caller has not
% already run workspace_ID2433, then remove only those temporary values.
hadBackbone = evalin('base', "exist('backbone','var') == 1");
hadInitialStates = evalin('base', ...
    "exist('hysteresisInitialStates','var') == 1");
if ~hadBackbone
    assignin('base', 'backbone', load_backbone_ID2433());
end
if ~hadInitialStates
    temporaryBackbone = evalin('base', 'backbone');
    assignin('base', 'hysteresisInitialStates', repmat( ...
        peak_oriented_initial_state_ID2433(), numel(temporaryBackbone), 1));
end
baseCleanup = onCleanup(@() removeTemporaryBaseValues( ...
    hadBackbone, hadInitialStates));

new_system(library, 'Library');
cleanup = onCleanup(@() closeIfLoaded(library));

subsystem = [library '/Story Restoring Forces'];
add_block('simulink/Ports & Subsystems/Subsystem', subsystem, ...
    'Position', [120 80 350 180], ...
    'BackgroundColor', 'lightBlue');
Simulink.SubSystem.deleteContents(subsystem);

add_block('simulink/Ports & Subsystems/In1', ...
    [subsystem '/Interstory displacement mm'], ...
    'PortDimensions', '5', 'Position', [35 73 65 87]);
add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function', ...
    [subsystem '/Committed peak-oriented hysteresis'], ...
    'FunctionName', 'story_restoring_forces_sfun_ID2433', ...
    'Parameters', 'backbone,hysteresisInitialStates', ...
    'Position', [120 45 355 115]);
add_block('simulink/Ports & Subsystems/Out1', ...
    [subsystem '/Story restoring force kN'], ...
    'PortDimensions', '5', 'Position', [415 73 445 87]);

add_line(subsystem, ...
    'Interstory displacement mm/1', 'Committed peak-oriented hysteresis/1');
add_line(subsystem, ...
    'Committed peak-oriented hysteresis/1', 'Story restoring force kN/1');

set_param(subsystem, 'AttributesFormatString', ...
    'delta: 5 x mm\nFstory: 5 x kN');
save_system(library, libraryFile);
close_system(library, 0);
end

function removeTemporaryBaseValues(hadBackbone, hadInitialStates)
if ~hadBackbone
    evalin('base', 'clear backbone');
end
if ~hadInitialStates
    evalin('base', 'clear hysteresisInitialStates');
end
end

function closeIfLoaded(library)
if bdIsLoaded(library)
    close_system(library, 0);
end
end
