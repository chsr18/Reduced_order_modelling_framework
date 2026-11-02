function [Fstory, newStates] = story_restoring_forces_ID2433( ...
    delta, oldStates, backbone)
% Evaluate independent storey springs at one trial/accepted displacement.
% delta: interstorey displacements in mm, one per backbone entry.
% Fstory: column vector of storey shears in kN. Floor forces are Ts'*Fstory.
% Caller commits newStates only after accepting the integration step.
n = numel(backbone);
if ~isvector(delta) || numel(delta) ~= n || numel(oldStates) ~= n
    error('ID2433:StoreyCount', 'Supply one displacement and state per storey.');
end
Fstory = zeros(n, 1);
newStates = oldStates;
for s = 1:n
    lowerBound = backbone(s).dNeg(1);
    upperBound = backbone(s).dPos(end);
    rangeTolerance = max(1e-6, 1e-8 * max( ...
        [1, abs(delta(s)), abs(lowerBound), abs(upperBound)]));
    if delta(s) < lowerBound - rangeTolerance || ...
            delta(s) > upperBound + rangeTolerance
        error('ID2433:BackboneRange', ...
            ['Storey %d trial displacement %.17g mm is outside the ' ...
            'calibrated range [%.17g, %.17g] mm.'], ...
            s, delta(s), lowerBound, upperBound);
    end
    % Snap only floating-point noise at an exact calibrated endpoint. This
    % is not extrapolation and does not hide a meaningful range exceedance.
    trialDisplacement = min(max(delta(s), lowerBound), upperBound);
    [Fstory(s), newStates(s)] = peak_oriented_step_ID2433( ...
        trialDisplacement, oldStates(s), s, backbone);
end
end
