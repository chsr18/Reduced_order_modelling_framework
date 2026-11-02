function F = backbone_force_ID2433(delta, storey, backbone)
% Piecewise-linear force on the monotonic backbone

if delta >= 0
    d = backbone(storey).dPos;
    f = backbone(storey).FPos;
else
    d = backbone(storey).dNeg;
    f = backbone(storey).FNeg;
end

if delta < d(1) || delta > d(end)
    error('Displacement is outside the calibrated backbone range.');
end

F = interp1(d, f, delta, 'linear');

end