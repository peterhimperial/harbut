function stats = diagnoseTravelTimeGradient()
%DIAGNOSETRAVELTIMEGRADIENT Check the TFT data-misfit gradient numerically.
%
% This compares finite differences of the eikonal forward model with the
% rayProject adjoint.  It deliberately makes no assertion about the
% historical factor multiplying the projected residual: the diagnostic is
% intended to determine that factor before harbut.internal.timeOfFlight is changed.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));
    harbut.internal.requireEikonalSolver(true);

    c0 = 1500;
    dx = 1.0e-3;
    gx = (-25:25) * dx;
    gy = (-25:25) * dx;
    centre = [mean(gx), mean(gy)];
    [X, Y] = ndgrid(gx, gy);

    nSources = 8;
    nReceivers = 9;
    sourceAngles = (0:nSources-1).' * 2*pi/nSources;
    receiverAngles = (0:nReceivers-1).' * 2*pi/nReceivers + 0.17;
    sources = 20e-3 * [cos(sourceAngles), sin(sourceAngles)];
    receivers = 19e-3 * [cos(receiverAngles), sin(receiverAngles)];

    % Use two nearby smooth models so the residual is nonzero while the
    % ray geometry remains well behaved under small perturbations.
    modelVelocity = c0 ...
        + 25 * exp(-((X + 3e-3).^2 + (Y - 2e-3).^2) / (2*(6e-3)^2));
    trueVelocity = c0 ...
        + 45 * exp(-((X - 2e-3).^2 + (Y + 1e-3).^2) / (2*(5e-3)^2));

    slowness = 1 ./ modelVelocity;
    trueSlowness = 1 ./ trueVelocity;

    travelTimes = eikonal.eikonalField(slowness, dx, centre, sources);
    trueTravelTimes = eikonal.eikonalField(trueSlowness, dx, centre, sources);
    predicted = sampleTravelTimes(travelTimes, gx, gy, receivers);
    observed = sampleTravelTimes(trueTravelTimes, gx, gy, receivers);
    residual = observed - predicted;

    ds = 0.5 * dx;  % Same ray-integration spacing as harbut.internal.timeOfFlight.

    % rayProject is the historical least-squares ray backprojector used by
    % harbut.internal.timeOfFlight. Its transverse cosine/Hann deposition kernel has a
    % discrete normalisation of 2*dx, so the projector is expected to be
    % approximately 2*J', where J maps slowness perturbations to travel-time
    % perturbations. Therefore -eikonal.rayProject(residual) should approximate the
    % gradient of sum(residual.^2) directly.
    projectedResidual = eikonal.rayProject(travelTimes, dx, centre, sources, ...
        receivers, residual, ds);

    currentGradient = -projectedResidual;
    twiceGradient = -2 * projectedResidual;

    directions = makeDirections(X, Y, slowness);
    eta = 3e-3;

    fprintf('Travel-time/data-misfit gradient diagnostics\n');
    fprintf('Objective: sum((observed - predicted).^2)\n');
    fprintf('ray step ds/dx = %.3g\n\n', ds/dx);

    stats = struct();
    stats.eta = eta;
    directionResults = cell(1, size(directions, 3));

    for k = 1:size(directions, 3)
        direction = directions(:, :, k);
        result = checkDirection(slowness, direction, eta, observed, ...
            residual, gx, gy, dx, centre, sources, receivers, ...
            projectedResidual, currentGradient, twiceGradient);

        directionResults{k} = result;

        fprintf('Direction %d\n', k);
        fprintf('  <r, J d> finite difference = % .8e\n', result.forwardDirectional);
        fprintf('  <P r, d> rayProject        = % .8e\n', result.projectedDirectional);
        fprintf('  rayProject / J'' scale      = %.6g\n', result.projectorScale);
        fprintf('  objective finite difference = % .8e\n', result.objectiveDirectional);
        fprintf('  current gradient dot d      = % .8e\n', result.currentGradientDirectional);
        fprintf('  2x gradient dot d           = % .8e\n', result.twiceGradientDirectional);
        fprintf('  FD/current ratio            = %.6g\n', result.currentScaleRatio);
        fprintf('  current-gradient rel err    = %.3g\n', result.currentRelativeError);
        fprintf('  2x-gradient rel err         = %.3g\n\n', result.twiceRelativeError);
    end

    stats.directions = [directionResults{:}];

    % Show finite-difference convergence for the first direction.  This
    % helps distinguish a genuine scaling issue from too-large/too-small
    % perturbations or ray switching in the eikonal solve.
    etaValues = [1e-2, 3e-3, 1e-3, 3e-4];
    convergence = zeros(numel(etaValues), 4);
    fprintf('Direction 1 finite-difference convergence\n');
    fprintf('       eta          dPhi/deta       FD/current    rel err vs 2x\n');
    for k = 1:numel(etaValues)
        result = checkDirection(slowness, directions(:, :, 1), etaValues(k), ...
            observed, residual, gx, gy, dx, centre, sources, receivers, ...
            projectedResidual, currentGradient, twiceGradient);
        convergence(k, :) = [etaValues(k), result.objectiveDirectional, ...
            result.currentScaleRatio, result.twiceRelativeError];
        fprintf('  %9.1e   % .8e   %10.6f      %.3g\n', convergence(k, :));
    end

    stats.convergence = convergence;

    currentErrors = [stats.directions.currentRelativeError];
    projectorScales = [stats.directions.projectorScale];
    twiceErrors = [stats.directions.twiceRelativeError];

    % rayProject is an approximate, smoothed ray projector rather than the
    % exact discrete adjoint of the eikonal solve, so a few per cent mismatch
    % is expected. What matters here is the sign and scale used by TFT.
    assert(max(currentErrors) < 0.05, ...
        'TFT data-misfit gradient disagrees with finite differences by more than 5%%.');
    assert(max(abs(projectorScales - 2)) < 0.15, ...
        'rayProject no longer has the expected approximately 2*J'' normalisation.');
    assert(min(twiceErrors) > 0.3, ...
        'An additional factor of two is unexpectedly consistent with the objective.');

    fprintf('Travel-time gradient check passed.\n');
end


function result = checkDirection(slowness, direction, eta, observed, residual, ...
    gx, gy, dx, centre, sources, receivers, projectedResidual, ...
    currentGradient, twiceGradient)

    sPlus = slowness + eta * direction;
    sMinus = slowness - eta * direction;

    if any(sPlus(:) <= 0) || any(sMinus(:) <= 0)
        error('harbut:diagnoseTravelTimeGradient:negativeSlowness', ...
            'Finite-difference perturbation produced non-positive slowness.');
    end

    ttPlus = eikonal.eikonalField(sPlus, dx, centre, sources);
    ttMinus = eikonal.eikonalField(sMinus, dx, centre, sources);
    predPlus = sampleTravelTimes(ttPlus, gx, gy, receivers);
    predMinus = sampleTravelTimes(ttMinus, gx, gy, receivers);

    jDirection = (predPlus - predMinus) / (2 * eta);
    forwardDirectional = sum(residual(:) .* jDirection(:));
    projectedDirectional = sum(projectedResidual(:) .* direction(:));

    phiPlus = sum((observed(:) - predPlus(:)).^2);
    phiMinus = sum((observed(:) - predMinus(:)).^2);
    objectiveDirectional = (phiPlus - phiMinus) / (2 * eta);

    currentGradientDirectional = sum(currentGradient(:) .* direction(:));
    twiceGradientDirectional = sum(twiceGradient(:) .* direction(:));

    result.forwardDirectional = forwardDirectional;
    result.projectedDirectional = projectedDirectional;
    result.projectorScale = projectedDirectional / forwardDirectional;
    result.objectiveDirectional = objectiveDirectional;
    result.currentGradientDirectional = currentGradientDirectional;
    result.twiceGradientDirectional = twiceGradientDirectional;
    result.currentScaleRatio = objectiveDirectional / currentGradientDirectional;
    result.currentRelativeError = relativeError(objectiveDirectional, currentGradientDirectional);
    result.twiceRelativeError = relativeError(objectiveDirectional, twiceGradientDirectional);
end


function directions = makeDirections(X, Y, slowness)
    d1 = exp(-((X + 1e-3).^2 + (Y - 2e-3).^2) / (2*(7e-3)^2));
    d2 = exp(-((X - 7e-3).^2 + (Y + 5e-3).^2) / (2*(5e-3)^2)) ...
        - 0.65 * exp(-((X + 8e-3).^2 + (Y - 4e-3).^2) / (2*(6e-3)^2));
    d3 = cos(pi * X / max(abs(X(:)))) .* sin(pi * Y / max(abs(Y(:)))) ...
        .* exp(-(X.^2 + Y.^2) / (2*(14e-3)^2));

    directions = cat(3, d1, d2, d3);

    % eta=1 would correspond to a maximum 5% slowness perturbation.  The
    % actual diagnostic eta is much smaller, keeping the finite difference
    % safely in the local linear regime.
    scale = 0.05 * mean(slowness(:));
    for k = 1:size(directions, 3)
        directions(:, :, k) = directions(:, :, k) ...
            / max(abs(directions(:, :, k)), [], 'all') * scale;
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


function err = relativeError(a, b)
    err = abs(a - b) / max([abs(a), abs(b), eps]);
end
