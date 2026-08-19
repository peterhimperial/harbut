function tftVel = timeOfFlight(tMat, c0, sx, sy, rx, ry, gx, gy, ...
    nIts, gradFact, epsTV, eps, eps2, bgC, bgGx, bgGy)
%TIMEOFFLIGHT Perform bent-ray time-of-flight tomography.
%
% tftVel = harbut.internal.timeOfFlight(tMat, c0, sx, sy, rx, ry, gx, gy, ...
%     nIts, gradFact, epsTV, eps, eps2)
% tftVel = harbut.internal.timeOfFlight(..., bgC, bgGx, bgGy)
%
% tftVel
%     Reconstructed velocity field. The first dimension is x and the
%     second dimension is y.
%
% tMat
%     Relative arrival-time matrix, size (nReceivers, nSources). NaN
%     entries are ignored.
%
% c0
%     Homogeneous reference velocity.
%
% sx, sy, rx, ry
%     Source and receiver coordinates.
%
% gx, gy
%     Uniform reconstruction-grid coordinates. Spatial fields use x as
%     the first dimension and y as the second.
%
% nIts
%     Number of inversion iterations.
%
% gradFact
%     Scale factor applied to the descent direction.
%
% epsTV, eps, eps2
%     Weights for total-variation, first-derivative and second-derivative
%     regularisation respectively. Set a weight to zero to disable it.
%
% bgC, bgGx, bgGy
%     Optional initial background velocity field and its grid coordinates.
%
% Written by P. Huthwaite, June 2011.
% Regularisation added September 2011 (PH).

    if nargin ~= 13 && nargin ~= 16
        error('harbut:timeOfFlight:invalidNumInputs', ...
            'timeOfFlight requires either 13 or 16 input arguments.');
    end

    harbut.internal.requireEikonalSolver(true);

    npx = length(gx);
    npy = length(gy);
    dpx = gx(2) - gx(1);
    centre = [mean(gx), mean(gy)];
    sources = [sx(:), sy(:)];
    receivers = [rx(:), ry(:)];
    nSrc = size(sources, 1);
    nRec = size(receivers, 1);

    if ~isequal(size(tMat), [nRec, nSrc])
        error('harbut:timeOfFlight:dataSize', ...
            'tMat must have size (nReceivers, nSources).');
    end

    % Distance stepped along each ray during the projection.
    ds = dpx * 0.5;

    % Homogeneous incident field. Measured times are interpreted relative
    % to this field.
    tftVel = ones(npx, npy) * c0;
    s = 1 ./ tftVel;
    distInc = eikonal.eikonalField(s, dpx, centre, sources);
    tMatInc = sampleTravelTimes(distInc, gx, gy, receivers);

    if nargin == 13
        % The homogeneous reference is also the initial reconstruction, so
        % the first predicted relative travel-time perturbation is zero.
        dist = distInc;
        resMat = tMat;
    else
        % Start from the supplied background, resampled onto the inversion
        % grid using c0 outside its defined region.
        [GX, GY] = ndgrid(gx, gy);
        tftVel = interp2(bgGy, bgGx, bgC, GY, GX, '*linear', c0);
        s = 1 ./ tftVel;
        dist = eikonal.eikonalField(s, dpx, centre, sources);
        tMatTest = sampleTravelTimes(dist, gx, gy, receivers);
        resMat = tMat - (tMatTest - tMatInc);
    end

    [R, gradR] = harbut.internal.getGrad2nd(s, dpx);
    [F, gradF] = harbut.internal.getGrad1st(s, dpx);
    [TV, gradTV] = harbut.internal.getGradTotVar(s);

    resMat(~isfinite(resMat)) = 0;
    costFn = sum(sum(resMat.^2)) ...
        + R * eps2 + F * eps + TV * epsTV;

    grad = eikonal.rayProject(dist, dpx, centre, sources, receivers, -resMat, ds) ...
        + gradR * eps2 + gradF * eps + gradTV * epsTV;

    descDir = zeros(size(s));

    % Backtracking line-search constants.
    beta = 0.7;
    alpha = 0.15;


    for itCnt = 1:nIts
        if itCnt > 1
            gammaNum = sum(sum(grad.^2));
            gamma = gammaNum / gammaNumPrev;
            gammaNumPrev = gammaNum;
        else
            gammaNum = sum(sum(grad.^2));
            gamma = 0;
            gammaNumPrev = gammaNum;
        end

        descDir = -grad * gradFact + gamma * descDir;
        mu = sum(sum(descDir .* grad));

        % Start each backtracking search from the full trial step. A step
        % reduced in one inversion iteration should not permanently limit
        % all later iterations.
        t = 1;
        lineSearchCnt = 0;
        accepted = false;
        while true
            lineSearchCnt = lineSearchCnt + 1;
            sTest = s + descDir * t;
            sTest(sTest < 0) = 1 ./ c0;

            % Keep the trial travel-time field separate from the accepted
            % field. If the line search fails, dist must continue to match s.
            distTest = eikonal.eikonalField(sTest, dpx, centre, sources);
            tMatTest = sampleTravelTimes(distTest, gx, gy, receivers);

            resMatTest = tMat - (tMatTest - tMatInc);
            resMatTest(~isfinite(resMatTest)) = 0;

            [R, ~] = harbut.internal.getGrad2nd(sTest, dpx);
            [F, ~] = harbut.internal.getGrad1st(sTest, dpx);
            [TV, ~] = harbut.internal.getGradTotVar(sTest);

            costFnTest = sum(sum(resMatTest.^2)) ...
                + R * eps2 + F * eps + TV * epsTV;

            if costFnTest < costFn + alpha * t * mu
                accepted = true;
                break
            end

            if lineSearchCnt > 5
                break
            end

            t = t * beta;
        end

        if accepted
            costFn = costFnTest;
            resMat = resMatTest;
            s = sTest;
            dist = distTest;
        else
            % No tested step satisfied the Armijo condition. Retain the
            % current model and restart the conjugate-gradient direction.
            descDir = zeros(size(descDir));
        end


        if itCnt == nIts
            break
        end

        [~, gradR] = harbut.internal.getGrad2nd(s, dpx);
        [~, gradF] = harbut.internal.getGrad1st(s, dpx);
        [~, gradTV] = harbut.internal.getGradTotVar(s);

        grad = eikonal.rayProject(dist, dpx, centre, sources, receivers, -resMat, ds) ...
            + gradR * eps2 + gradF * eps + gradTV * epsTV;
    end

    tftVel = 1 ./ s;
end


function tMat = sampleTravelTimes(travelTimes, gx, gy, receivers)
%SAMPLETRAVELTIMES Interpolate x-first travel-time fields at receivers.

    nSources = size(travelTimes, 3);
    nReceivers = size(receivers, 1);
    tMat = zeros(nReceivers, nSources);

    for source = 1:nSources
        % interp2 follows matrix row/column ordering, hence the transpose at
        % this interface. Internal spatial fields remain x-first.
        tMat(:, source) = interp2(gx, gy, travelTimes(:, :, source).', ...
            receivers(:, 1), receivers(:, 2));
    end
end
