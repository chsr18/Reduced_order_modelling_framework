function backbone = load_backbone_ID2433(modelFolder)
% With no argument, load the active project input; explicit folders are supported.
% A yield_points.csv beside the envelope supplies the yield displacements
% (see python_scripts/build_hybrid_backbone_ID2433.py). Folders without it
% keep the earlier largest-slope-drop rule.
if nargin == 0
    modelFolder = fullfile(fileparts(mfilename('fullpath')),'input_data');
end

B = readtable(fullfile(modelFolder, ...
    'envelope_points_all_roof_drifts.csv'));

yieldFile = fullfile(modelFolder, 'yield_points.csv');
useYieldFile = isfile(yieldFile);
if useYieldFile
    Y = readtable(yieldFile);
end

backbone = repmat(struct( ...
    'dPos', [], 'FPos', [], ...
    'dNeg', [], 'FNeg', [], ...
    'kUnload', [], ...
    'dyPos', [], 'FyPos', [], ...
    'dyNeg', [], 'FyNeg', []), 5, 1);

for s = 1:5
    P = B(B.story == s & ...
        strcmpi(string(B.direction),'positive'), :);

    N = B(B.story == s & ...
        strcmpi(string(B.direction),'negative'), :);

    % Use the first three small-drift points from both directions to
    % calculate one initial backbone/unloading stiffness for this storey.
    backbone(s).kUnload = initialBackboneStiffness(P, N);

    if ~useYieldFile
        % Earlier rule: the knee where the consecutive backbone slopes have
        % their largest reduction, considering the initial range through
        % 1.5% roof drift.  Directions are evaluated separately.
        [backbone(s).dyPos, backbone(s).FyPos] = ...
            backboneYieldPoint(P, 1.0);
        [backbone(s).dyNeg, backbone(s).FyNeg] = ...
            backboneYieldPoint(N, -1.0);
    end

    P = sortrows(P, ...
        'interstory_disp_rel_gravity_mm', 'ascend');

    N = sortrows(N, ...
        'interstory_disp_rel_gravity_mm', 'ascend');

    backbone(s).dPos = ...
        [0; P.interstory_disp_rel_gravity_mm];

    backbone(s).FPos = ...
        [0; P.story_restoring_force];

    backbone(s).dNeg = ...
        [N.interstory_disp_rel_gravity_mm; 0];

    backbone(s).FNeg = ...
        [N.story_restoring_force; 0];

    if useYieldFile
        [backbone(s).dyPos, backbone(s).FyPos] = ...
            explicitYieldPoint(Y, s, 'positive', backbone(s));
        [backbone(s).dyNeg, backbone(s).FyNeg] = ...
            explicitYieldPoint(Y, s, 'negative', backbone(s));
    end
end

end


function [dy, Fy] = explicitYieldPoint(Y, s, direction, b)
% Yield displacement from yield_points.csv. The force is read from this
% backbone, so reaching the yield target joins the envelope without a jump.

row = Y(Y.story == s & strcmpi(string(Y.direction), direction), :);
if height(row) ~= 1
    error('ID2433:YieldPoints', ...
        'yield_points.csv needs exactly one %s row for Story %d.', direction, s);
end
% The yield line depends on kUnload; a changed envelope needs new points.
if abs(row.kUnload_kN_per_mm - b.kUnload) > 1e-8 * b.kUnload
    error('ID2433:YieldPoints', ['Story %d yield points were derived with ' ...
        'kUnload = %.10g kN/mm but the envelope gives %.10g kN/mm. ' ...
        'Rerun build_hybrid_backbone_ID2433.py.'], ...
        s, row.kUnload_kN_per_mm, b.kUnload);
end

dy = row.dy_mm;
if strcmpi(direction, 'positive')
    d = b.dPos;  F = b.FPos;  inside = dy > 0 && dy < d(end);
else
    d = b.dNeg;  F = b.FNeg;  inside = dy < 0 && dy > d(1);
end
if ~inside
    error('ID2433:YieldPoints', ...
        'Story %d %s yield %.6g mm lies outside its backbone.', s, direction, dy);
end
Fy = interp1(d, F, dy, 'linear');
end


function kInitial = initialBackboneStiffness(P, N)
% Fit one line through the origin using the 0.05%, 0.1% and 0.5% points.

P = sortrows(P, 'target_abs_drift', 'ascend');
N = sortrows(N, 'target_abs_drift', 'ascend');

numberOfLinearPoints = 3;
P = P(1:numberOfLinearPoints, :);
N = N(1:numberOfLinearPoints, :);

d = [P.interstory_disp_rel_gravity_mm; ...
     N.interstory_disp_rel_gravity_mm];
F = [P.story_restoring_force; ...
     N.story_restoring_force];

kInitial = sum(d .* F) / sum(d .* d);
end


function [dy, Fy] = backboneYieldPoint(branch, directionSign)
% Locate the strongest stiffness-change knee through 1.5% roof drift.

branch = sortrows(branch, 'target_abs_drift', 'ascend');
branch = branch(branch.target_abs_drift <= 0.015, :);

if height(branch) < 5
    error('At least five envelope levels through 1.5%% are required.');
end

dMagnitude = [0; abs(branch.interstory_disp_rel_gravity_mm)];
FMagnitude = [0; abs(branch.story_restoring_force)];

segmentStiffness = diff(FMagnitude) ./ diff(dMagnitude);
stiffnessReduction = ...
    segmentStiffness(1:end-1) - segmentStiffness(2:end);

[largestReduction, reductionIndex] = max(stiffnessReduction);
if largestReduction <= 0
    error('No initial stiffness-reduction point was found.');
end

% The yield point is shared by the segments on either side of the drop.
yieldPointIndex = reductionIndex + 1;
dy = directionSign * dMagnitude(yieldPointIndex);
Fy = directionSign * FMagnitude(yieldPointIndex);
end
