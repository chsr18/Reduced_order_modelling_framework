function story_restoring_forces_sfun_ID2433(block)
% Five-storey rate-independent restoring-force wrapper for continuous NLTHA.
%
% Input:  delta, 5 interstorey displacements in mm.
% Output: Fstory, 5 total storey restoring forces in kN.
%
% Outputs evaluates a pure trial from the last committed history. Update is
% the only callback that writes history, and Simulink invokes Update at major
% time steps. Consequently repeated minor/rejected solver evaluations cannot
% advance reversal memory. The instance-specific history is stored in DWork,
% not persistent variables, globals, block UserData, or an external delay.

block.NumDialogPrms = 2; % backbone, initial states
block.DialogPrmsTunable = {'Nontunable', 'Nontunable'};

block.NumInputPorts = 1;
block.NumOutputPorts = 1;
block.SetPreCompPortInfoToDefaults;

block.InputPort(1).Dimensions = 5;
block.InputPort(1).DatatypeID = 0; % double
block.InputPort(1).Complexity = 'Real';
block.InputPort(1).DirectFeedthrough = true;

block.OutputPort(1).Dimensions = 5;
block.OutputPort(1).DatatypeID = 0; % double
block.OutputPort(1).Complexity = 'Real';

% The force must follow displacement during continuous-solver minor trials.
% History, however, is committed only by Update at accepted major steps.
block.SampleTimes = [0 0];
block.SimStateCompliance = 'DefaultSimState';

block.RegBlockMethod('CheckParameters', @checkParameters);
block.RegBlockMethod('PostPropagationSetup', @postPropagationSetup);
block.RegBlockMethod('InitializeConditions', @initializeConditions);
block.RegBlockMethod('Outputs', @outputs);
block.RegBlockMethod('Update', @update);
end

function checkParameters(block)
backbone = block.DialogPrm(1).Data;
initialStates = block.DialogPrm(2).Data;

if ~isstruct(backbone) || numel(backbone) ~= 5
    error('ID2433:SfunBackbone', ...
        'The first parameter must contain five backbone structures.');
end
if ~isstruct(initialStates) || numel(initialStates) ~= 5
    error('ID2433:SfunInitialStates', ...
        'The second parameter must contain five hysteresis state structures.');
end

% The constitutive routine performs the authoritative schema/range checks.
% This zero-displacement trial also rejects stale state schemas at compile.
story_restoring_forces_ID2433(zeros(5, 1), initialStates, backbone);
end

function postPropagationSetup(block)
block.NumDworks = 1;
block.Dwork(1).Name = 'committedHysteresisHistory';
block.Dwork(1).Dimensions = numel(packStates(block.DialogPrm(2).Data));
block.Dwork(1).DatatypeID = 0; % double
block.Dwork(1).Complexity = 'Real';
block.Dwork(1).UsedAsDiscState = true;
end

function initializeConditions(block)
block.Dwork(1).Data = packStates(block.DialogPrm(2).Data);
end

function outputs(block)
committedStates = unpackStates(block.Dwork(1).Data);
[Fstory, ~] = evaluateCurrentTrial(block, committedStates);
block.OutputPort(1).Data = Fstory;
end

function update(block)
committedStates = unpackStates(block.Dwork(1).Data);
[~, acceptedStates] = evaluateCurrentTrial(block, committedStates);
block.Dwork(1).Data = packStates(acceptedStates);
end

function [Fstory, trialStates] = evaluateCurrentTrial(block, committedStates)
try
    [Fstory, trialStates] = story_restoring_forces_ID2433( ...
        block.InputPort(1).Data(:), committedStates, ...
        block.DialogPrm(1).Data);
catch exception
    if strcmp(exception.identifier, 'ID2433:BackboneRange')
        error('ID2433:BackboneRange', 'At t = %.17g s: %s', ...
            block.CurrentTime, exception.message);
    end
    rethrow(exception);
end
end

function packed = packStates(states)
states = states(:);
template = peak_oriented_initial_state_ID2433();
numberOfScalars = 22;
historySize = numel(template.reversalHistory);
valuesPerStorey = numberOfScalars + historySize;
packed = zeros(valuesPerStorey * numel(states), 1);

for storey = 1:numel(states)
    state = states(storey);
    scalarValues = [ ...
        state.stateVersion; state.initialized; state.dPrev; state.FPrev; ...
        state.lastIncrementDirection; state.mode; ...
        state.dPeakPos; state.FAtPeakPos; ...
        state.dPeakNeg; state.FAtPeakNeg; ...
        state.hasYieldedPos; state.hasYieldedNeg; ...
        state.dAnchor; state.FAnchor; state.kPath; state.dForceZero; ...
        state.dTarget; state.FTarget; state.targetDirection; ...
        state.targetKind; state.targetReturnIndex; state.numberOfReversals];
    if numel(state.reversalHistory) ~= historySize
        error('ID2433:SfunHistorySize', ...
            'All initial state histories must use the current fixed size.');
    end
    first = (storey - 1) * valuesPerStorey + 1;
    packed(first:first + numberOfScalars - 1) = scalarValues;
    packed(first + numberOfScalars:first + valuesPerStorey - 1) = ...
        state.reversalHistory(:);
end
end

function states = unpackStates(packed)
template = peak_oriented_initial_state_ID2433();
numberOfScalars = 22;
historyRows = size(template.reversalHistory, 1);
historyColumns = size(template.reversalHistory, 2);
valuesPerStorey = numberOfScalars + historyRows * historyColumns;

if mod(numel(packed), valuesPerStorey) ~= 0
    error('ID2433:SfunPackedState', 'The packed DWork state has invalid size.');
end
numberOfStoreys = numel(packed) / valuesPerStorey;
states = repmat(template, numberOfStoreys, 1);

for storey = 1:numberOfStoreys
    first = (storey - 1) * valuesPerStorey + 1;
    values = packed(first:first + numberOfScalars - 1);
    history = packed(first + numberOfScalars:first + valuesPerStorey - 1);

    states(storey).stateVersion = values(1);
    states(storey).initialized = values(2);
    states(storey).dPrev = values(3);
    states(storey).FPrev = values(4);
    states(storey).lastIncrementDirection = values(5);
    states(storey).mode = values(6);
    states(storey).dPeakPos = values(7);
    states(storey).FAtPeakPos = values(8);
    states(storey).dPeakNeg = values(9);
    states(storey).FAtPeakNeg = values(10);
    states(storey).hasYieldedPos = values(11);
    states(storey).hasYieldedNeg = values(12);
    states(storey).dAnchor = values(13);
    states(storey).FAnchor = values(14);
    states(storey).kPath = values(15);
    states(storey).dForceZero = values(16);
    states(storey).dTarget = values(17);
    states(storey).FTarget = values(18);
    states(storey).targetDirection = values(19);
    states(storey).targetKind = values(20);
    states(storey).targetReturnIndex = values(21);
    states(storey).numberOfReversals = values(22);
    states(storey).reversalHistory = reshape( ...
        history, historyRows, historyColumns);
end
end
