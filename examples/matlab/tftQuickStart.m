function result = tftQuickStart(doPlot)
%TFTQUICKSTART Generate synthetic travel times and run a short TFT inversion.
%
% Requires the separately maintained eikonal_solver MATLAB functions.

    if nargin < 1
        doPlot = true;
    end

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    addpath(fullfile(repoRoot, 'matlab'));
    requireEikonalSolver(true);

    c0 = 1500;
    dx = 1.5e-3;
    gx = (-10:10) * dx;
    gy = (-10:10) * dx;
    [X, Y] = ndgrid(gx, gy);
    trueVelocity = c0 + 30 * exp(-((X - 2e-3).^2 + ...
        (Y + 1e-3).^2) / (5e-3)^2);

    nTrans = 12;
    radius = 12e-3;
    alpha = (0:nTrans-1).' / nTrans * 2*pi;
    points = radius * [cos(alpha), sin(alpha)];

    centre = [mean(gx), mean(gy)];
    trueTimes = eikonal.eikonalField(1 ./ trueVelocity, dx, centre, points);
    referenceTimes = eikonal.eikonalField(ones(size(trueVelocity)) ./ c0, ...
        dx, centre, points);
    tMat = sampleTravelTimes(trueTimes, gx, gy, points) - ...
        sampleTravelTimes(referenceTimes, gx, gy, points);
    tMat(1:size(tMat, 1)+1:end) = NaN;

    velocity = tftReconstruct(tMat, c0, points, points, gx, gy, ...
        3, 2, 0, 0, 0);

    result.velocity = velocity;
    result.trueVelocity = trueVelocity;
    result.tMat = tMat;
    result.gx = gx;
    result.gy = gy;
    result.points = points;

    if doPlot
        figure
        imagesc(gy*1e3, gx*1e3, velocity)
        axis image
        set(gca, 'YDir', 'normal')
        xlabel('y (mm)')
        ylabel('x (mm)')
        title('TFT velocity (m/s)')
        colorbar
    end
end


function tMat = sampleTravelTimes(travelTimes, gx, gy, receivers)
    nSources = size(travelTimes, 3);
    nReceivers = size(receivers, 1);
    tMat = zeros(nReceivers, nSources);
    for source = 1:nSources
        tMat(:, source) = interp2(gx, gy, travelTimes(:, :, source).', ...
            receivers(:, 1), receivers(:, 2));
    end
end
