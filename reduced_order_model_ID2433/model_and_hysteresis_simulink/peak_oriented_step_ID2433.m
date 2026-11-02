function [F, newState] = peak_oriented_step_ID2433( ...
    delta, oldState, storey, backbone)

% PEAK_ORIENTED_STEP_ID2433 advances one storey's peak-oriented hysteresis
% state from its last committed point to the trial displacement delta.
% The returned force and state belong to the trial point; the caller decides
% whether to commit newState after the numerical integration step is accepted.
%
% Inputs:
%   delta     - trial interstorey displacement for the selected storey [mm]
%   oldState  - last committed hysteresis state for that storey
%   storey    - integer index of the storey being evaluated
%   backbone  - array of storey backbone data and unloading stiffnesses
%
% Outputs:
%   F         - restoring force at delta [kN]
%   newState  - trial hysteresis state associated with F and delta
%
% Units: delta in mm, force in kN, stiffness in kN/mm.
%
% 0 ENVELOPE: supplied backbone; reversible before the first yield.
% 1 UNLOAD: elastic line from a reversal to its shifted force-zero point.
% 2 RELOAD: line from force-zero to an unresolved inner reversal, or the
%          directional envelope peak (yield fallback on an unvisited side).
% 3 RETURN: retrace the elastic line to the point that started unloading.
%
% Reversing on UNLOAD/RETURN retraces the same line. Reversing on RELOAD
% starts a new elastic branch and saves its parent. Closing a nested loop
% restores that parent; only reaching an envelope target enters mode 0.
% One monotonic input increment can cross multiple internal events.
%
% Pure trial/commit interface: this function NEVER commits oldState itself.
% Re-evaluate solver trials from the same committed state, then keep
% newState only after accepting the step. Use one state per storey.
% Fixed envelope and kUnload: no cumulative cyclic damage or pinching.

% -------------------------------------------------------------------------
% 1. Validate the trial displacement, storey number, and state structure.
% These checks stop invalid solver inputs or an obsolete saved-state schema
% before any force or history calculation is attempted.
% -------------------------------------------------------------------------
if ~(isscalar(delta) && isreal(delta) && isfinite(delta))
    error('ID2433:InvalidDisplacement', 'delta must be finite, real and scalar.');
end
if ~(isscalar(storey) && storey == floor(storey) && ...
        storey >= 1 && storey <= numel(backbone))
    error('ID2433:InvalidStorey', 'storey is outside the backbone array.');
end
requiredFields = {'stateVersion', 'initialized', 'dPrev', 'FPrev', ...
    'lastIncrementDirection', 'mode', 'dPeakPos', 'FAtPeakPos', ...
    'dPeakNeg', 'FAtPeakNeg', 'hasYieldedPos', 'hasYieldedNeg', ...
    'dAnchor', 'FAnchor', 'kPath', 'dForceZero', 'dTarget', 'FTarget', ...
    'targetDirection', 'targetKind', 'targetReturnIndex', ...
    'numberOfReversals', 'reversalHistory'};
if ~isstruct(oldState) || ~isscalar(oldState) || ...
        ~all(isfield(oldState, requiredFields)) || oldState.stateVersion ~= 2
    error('ID2433:StateVersion', ...
        'Reinitialize with peak_oriented_initial_state_ID2433 (state version 2).');
end

% Confirm that the fixed-size reversal stack has 12 columns, a positive
% capacity, and a valid integer count of active entries.
capacity = size(oldState.reversalHistory, 1);
if size(oldState.reversalHistory, 2) ~= 12 || capacity < 1 || ...
        oldState.numberOfReversals < 0 || ...
        oldState.numberOfReversals > capacity || ...
        oldState.numberOfReversals ~= floor(oldState.numberOfReversals)
    error('ID2433:InvalidHistory', 'Invalid reversal history storage or count.');
end

% Select this storey's backbone and verify the constant unloading stiffness
% and the calibrated displacement range used by the hysteresis rules.
b = backbone(storey);
if ~(isscalar(b.kUnload) && isfinite(b.kUnload) && b.kUnload > 0)
    error('ID2433:InvalidStiffness', 'kUnload must be finite and positive.');
end
if delta < b.dNeg(1) || delta > b.dPos(end)
    error('ID2433:BackboneRange', ...
        'Displacement is outside the calibrated backbone range.');
end

% -------------------------------------------------------------------------
% 2. Initialize the first point, or ignore a numerically insignificant move.
% -------------------------------------------------------------------------
% Work on a copy so oldState remains unchanged during a solver trial.
newState = oldState;

% The first evaluation lies directly on the supplied monotonic envelope.
% enterEnvelope also initializes peak/yield information and clears history.
if oldState.initialized == 0
    F = backbone_force_ID2433(delta, storey, backbone);
    newState = enterEnvelope(newState, delta, F, sign(delta), b);
    return
end

% Compare the new trial point with the last committed displacement.
increment = delta - oldState.dPrev;
if abs(increment) <= displacementTolerance(delta, oldState.dPrev)
    % Accumulate tiny movements against the last accepted displacement.
    % Do not overwrite the direction or create numerical reversal points.
    F = oldState.FPrev;
    return
end
direction = sign(increment);

% -------------------------------------------------------------------------
% 3. Detect a reversal of the externally imposed displacement direction.
% This is done once per call. The switch translates the current branch into
% the branch that must be followed after the reversal.
% -------------------------------------------------------------------------
% Detect the external reversal once, before consuming internal events.
if oldState.lastIncrementDirection ~= 0 && ...
        direction ~= oldState.lastIncrementDirection
    switch oldState.mode
        case 0
            % A reversal from a yielded envelope point begins elastic
            % unloading. Before first yield, motion simply retraces the
            % original piecewise-linear backbone.
            if oldState.hasYieldedPos || oldState.hasYieldedNeg
                newState = startUnloading(newState, direction, b);
            end
            % Before either side yields, reversals retrace the original
            % piecewise backbone. No change to its supplied calibration.
        case 1
            % Reversing during unloading returns along the same elastic line
            % toward the reversal point saved at the top of the stack.
            newState = startElasticReturn(newState, direction, b);
        case 2
            % During reloading, a reversal exactly at the zero-force point
            % retraces the existing elastic branch. Any later reversal opens
            % a new nested unloading loop and saves the interrupted branch.
            if abs(oldState.FPrev) <= b.kUnload * ...
                    displacementTolerance(oldState.dPrev, oldState.dAnchor)
                % At the force-zero event, retrace the elastic branch
                % that led here; do not introduce a zero-sized new loop.
                newState = startElasticReturn(newState, direction, b);
            else
                newState = startUnloading(newState, direction, b);
            end
        case 3
            % Reversing while returning to a saved point changes the motion
            % back to unloading on the same line; no new history is needed.
            % Reversal while retracing: travel back down the same elastic
            % line. Its starting reversal is already on the stack.
            newState.mode = 1;
            newState.dTarget = NaN;
            newState.FTarget = NaN;
            newState.targetKind = 0;
            newState.targetReturnIndex = 0;
            newState.targetDirection = 0;
        otherwise
            error('ID2433:UnknownMode', 'Unknown state.mode.');
    end
end
newState.lastIncrementDirection = direction;

% -------------------------------------------------------------------------
% 4. March from the previous point to delta through all internal events.
% A large solver increment can pass through force zero, close one or more
% nested loops, and reach the envelope. Each pass handles one active branch
% or event; every normal exit returns the force and corresponding state.
% -------------------------------------------------------------------------
% The event budget includes closing every saved loop in one large step.
for transition = 1:(4 * capacity + 16)
    switch newState.mode
        case 0
            % ENVELOPE: evaluate the supplied backbone directly, update
            % extrema/yield flags, and finish this trial evaluation.
            F = backbone_force_ID2433(delta, storey, backbone);
            newState = enterEnvelope(newState, delta, F, direction, b);
            return
        case 1
            % UNLOAD: follow the elastic line toward its zero-force point.
            % If zero is crossed, construct the next reload/return branch;
            % otherwise accept delta on the current unloading line.
            dEvent = newState.dForceZero;
            if eventReached(newState.dPrev, delta, dEvent, direction)
                newState = startReloadAtZero(newState, direction, b);
                if sameDisplacement(delta, dEvent)
                    F = 0;
                    return
                end
            else
                F = lineForce(newState, delta);
                newState = acceptPathPoint(newState, delta, F, direction);
                return
            end
        case {2, 3}
            % RELOAD or RETURN: follow the current line toward its target.
            % A nested-loop target restores the saved parent branch, while
            % an envelope/yield target transfers the response to mode 0.
            dEvent = newState.dTarget;
            if eventReached(newState.dPrev, delta, dEvent, direction)
                F = newState.FTarget;
                if newState.targetKind == 3
                    newState = restoreParent(newState, ...
                        newState.targetReturnIndex, direction);
                else
                    newState = enterEnvelope(newState, dEvent, F, direction, b);
                end
                if sameDisplacement(delta, dEvent)
                    return
                end
            else
                F = lineForce(newState, delta);
                newState = acceptPathPoint(newState, delta, F, direction);
                return
            end
        otherwise
            error('ID2433:UnknownMode', 'Unknown state.mode.');
    end
end

% Reaching this line means more transitions were required than the fixed
% history capacity can legitimately produce, indicating inconsistent state.
error('ID2433:EventLimit', 'Internal event limit exceeded; check history.');
end

function state = startUnloading(state, direction, b)
% STARTUNLOADING saves the interrupted branch and creates an elastic
% unloading line from the current reversal to its shifted zero-force point.

% Save the complete interrupted branch, not just the global peak.

% Verify that the new direction moves the current restoring force toward
% zero; moving it away from zero would violate the unloading definition.
tol = displacementTolerance(state.dPrev, state.dPrev);
if direction * state.FPrev > b.kUnload * tol
    error('ID2433:UnloadingDirection', ...
        'New unloading must move the current force toward zero.');
end

% Push all information needed to reconstruct the interrupted branch onto
% the reversal stack. This supports later closure of nested hysteresis loops.
n = state.numberOfReversals + 1;
if n > size(state.reversalHistory, 1)
    error('ID2433:HistoryOverflow', ...
        'Reversal stack is full. Increase its fixed capacity and reinitialize.');
end
state.reversalHistory(n, :) = [state.dPrev, state.FPrev, state.mode, ...
    state.dAnchor, state.FAnchor, state.kPath, state.dForceZero, ...
    state.dTarget, state.FTarget, state.targetDirection, ...
    state.targetKind, state.targetReturnIndex];
state.numberOfReversals = n;

% Define mode 1 as a line of slope kUnload through the reversal point. Its
% displacement-axis intercept is the next internal event.
state.mode = 1;
state.dAnchor = state.dPrev;
state.FAnchor = state.FPrev;
state.kPath = b.kUnload;
state.dForceZero = state.dAnchor - state.FAnchor / b.kUnload;
state.dTarget = NaN;
state.FTarget = NaN;
state.targetDirection = 0;
state.targetKind = 0;
state.targetReturnIndex = 0;
state.lastIncrementDirection = direction;
end

function state = startElasticReturn(state, direction, b)
% STARTELASTICRETURN configures mode 3 to retrace the unloading line toward
% the most recently saved reversal point.

% The active loop must have a saved reversal that can act as the target.
n = state.numberOfReversals;
if n < 1
    error('ID2433:MissingReturnPoint', 'Elastic return has no saved reversal.');
end

% Use the top stack entry as both line anchor and return target. The stored
% index tells restoreParent which branch to recover when the target is met.
state.mode = 3;
state.dAnchor = state.reversalHistory(n, 1);
state.FAnchor = state.reversalHistory(n, 2);
state.kPath = b.kUnload;
state.dForceZero = state.dAnchor - state.FAnchor / b.kUnload;
state.dTarget = state.dAnchor;
state.FTarget = state.FAnchor;
state.targetDirection = direction;
state.targetKind = 3;
state.targetReturnIndex = n;
state.lastIncrementDirection = direction;
assertTargetAhead(state, direction);
end

function state = startReloadAtZero(state, direction, b)
% STARTRELOADATZERO accepts the zero-force event and creates the straight
% reloading line from that point to the next peak-oriented target.

% First commit the internal zero crossing as the start of the new branch.
state.dPrev = state.dForceZero;
state.FPrev = 0;
state.dAnchor = state.dPrev;
state.FAnchor = 0;
state.lastIncrementDirection = direction;

% The preceding unresolved reversal closes a nested loop before a global
% peak. With one saved reversal there is no interior target on the other
% side, so the ordinary peak-oriented major-loop rule applies.
n = state.numberOfReversals;
if n >= 2
    % For a nested loop, target the previous saved reversal. Reaching it
    % closes the inner loop and restores its interrupted parent branch.
    state.targetReturnIndex = n - 1;
    state.dTarget = state.reversalHistory(n - 1, 1);
    state.FTarget = state.reversalHistory(n - 1, 2);
    state.targetKind = 3;
else
    % For a major loop, target the directional envelope peak already seen;
    % if that side has not yielded, use its first-yield point instead.
    [state.dTarget, state.FTarget, state.targetKind] = ...
        selectDirectionalTarget(state, direction, b);
    state.targetReturnIndex = 0;
end


% Check that the target is physically ahead and has the correct force sign,
% then compute the positive secant stiffness of the reloading branch.
state.targetDirection = direction;
assertTargetAhead(state, direction);
if direction * state.FTarget <= 0
    error('ID2433:TargetForce', 'Reload target must have the loading force sign.');
end
state.kPath = state.FTarget / (state.dTarget - state.dAnchor);
if ~(isfinite(state.kPath) && state.kPath > 0)
    error('ID2433:ReloadStiffness', 'Reload stiffness must be finite and positive.');
end
state.mode = 2;
end

function [dTarget, FTarget, kind] = selectDirectionalTarget(state, direction, b)
% SELECTDIRECTIONALTARGET chooses the next major-loop destination.
% kind = 2 denotes a previously reached envelope peak; kind = 1 denotes the
% first-yield fallback used when the requested side has not yet yielded.
if direction > 0
    % Positive loading aims at the stored positive peak when available.
    if state.hasYieldedPos && state.FAtPeakPos > 0
        dTarget = state.dPeakPos;
        FTarget = state.FAtPeakPos;
        kind = 2;
    else
        dTarget = b.dyPos;
        FTarget = b.FyPos;
        kind = 1;
    end
else
    % Negative loading follows the symmetric rule using negative quantities.
    if state.hasYieldedNeg && state.FAtPeakNeg < 0
        dTarget = state.dPeakNeg;
        FTarget = state.FAtPeakNeg;
        kind = 2;
    else
        dTarget = b.dyNeg;
        FTarget = b.FyNeg;
        kind = 1;
    end
end
end

function state = restoreParent(state, index, direction)
% RESTOREPARENT closes a nested loop and reconstructs the interrupted branch
% from the selected reversal-history row.

% Guard against a corrupt or stale return index before reading the stack.
if index < 1 || index > state.numberOfReversals
    error('ID2433:ReturnIndex', 'Saved return point is outside active history.');
end

% Restore every branch-defining value saved by startUnloading so motion can
% continue as if the now-closed child loop had not interrupted that branch.
h = state.reversalHistory(index, :);
state.dPrev = h(1);
state.FPrev = h(2);
state.mode = h(3);
state.dAnchor = h(4);
state.FAnchor = h(5);
state.kPath = h(6);
state.dForceZero = h(7);
state.dTarget = h(8);
state.FTarget = h(9);
state.targetDirection = h(10);
state.targetKind = h(11);
state.targetReturnIndex = h(12);
state.lastIncrementDirection = direction;

% Wipe only the completed loop and its children. Global peaks survive.
state.reversalHistory(index:end, :) = 0;
state.numberOfReversals = index - 1;
end

function state = enterEnvelope(state, delta, F, direction, b)
% ENTERENVELOPE accepts a point on the monotonic backbone, resets all active
% branch/loop data, and updates the global displacement peaks and yield flags.

% Store the accepted point and identify the active response as mode 0.
state.initialized = 1;
state = acceptPathPoint(state, delta, F, direction);
state.mode = 0;
state.dAnchor = delta;
state.FAnchor = F;
state.kPath = 0;
state.dForceZero = NaN;
state.dTarget = NaN;
state.FTarget = NaN;
state.targetDirection = 0;
state.targetKind = 0;
state.targetReturnIndex = 0;

% Once the response reaches the envelope, all nested reversal branches have
% been resolved, so the active history stack is cleared.
state.numberOfReversals = 0;
state.reversalHistory(:) = 0;

% Interior points never overwrite the displacement-extreme envelope peaks.
if delta > state.dPeakPos
    state.dPeakPos = delta;
    state.FAtPeakPos = F;
end
if delta < state.dPeakNeg
    state.dPeakNeg = delta;
    state.FAtPeakNeg = F;
end

% Record whether each side has ever reached its yield displacement. These
% flags determine whether a later reload targets a stored peak or first yield.
if delta >= b.dyPos
    state.hasYieldedPos = 1;
end
if delta <= b.dyNeg
    state.hasYieldedNeg = 1;
end
end

function F = lineForce(state, delta)
% LINEFORCE evaluates the active straight branch from its anchor and slope.
F = state.FAnchor + state.kPath * (delta - state.dAnchor);
end

function state = acceptPathPoint(state, delta, F, direction)
% ACCEPTPATHPOINT stores a point reached on the current branch and remembers
% the increment direction used for reversal detection on the next call.
state.dPrev = delta;
state.FPrev = F;
state.lastIncrementDirection = direction;
end

function assertTargetAhead(state, direction)
% ASSERTTARGETAHEAD ensures a reload/return target lies in the current travel
% direction by more than the displacement comparison tolerance.
if direction * (state.dTarget - state.dPrev) <= ...
        displacementTolerance(state.dPrev, state.dTarget)
    error('ID2433:TargetBehind', 'The return/reload target must lie ahead.');
end
end

function tf = eventReached(dStart, dEnd, dEvent, direction)
% EVENTREACHED reports whether the current increment reaches or crosses an
% internal event. It also rejects an event located behind the starting point.
tol = displacementTolerance(dStart, dEnd);
if direction * (dEvent - dStart) < -tol
    error('ID2433:EventBehind', 'Active branch event is behind the current motion.');
end
tf = direction * (dEnd - dEvent) >= -tol;
end

function tf = sameDisplacement(a, b)
% SAMEDISPLACEMENT compares two coordinates using the shared mixed tolerance.
tf = abs(a - b) <= displacementTolerance(a, b);
end

function tol = displacementTolerance(a, b)
% DISPLACEMENTTOLERANCE combines a 1e-6 mm absolute floor with a scale-aware
% relative term so event comparisons remain stable at small and large values.
tol = max(1e-6, 1e-8 * max([1, abs(a), abs(b)]));
end
