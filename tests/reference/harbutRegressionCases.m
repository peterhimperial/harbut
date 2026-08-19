function [outputs, inputs] = harbutRegressionCases(inputs)
%HARBUTREGRESSIONCASES Run deterministic TFT/HARBUT regression cases.
%
% [outputs, inputs] = harbutRegressionCases()
% outputs = harbutRegressionCases(inputs)
%
% These cases are intended to freeze the behaviour of the current MATLAB
% implementation before refactoring. They are not accuracy benchmarks.

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    addpath(fullfile(repoRoot, 'matlab'));
    addpath(fullfile(repoRoot, 'examples', 'matlab'));

    harbut.internal.requireEikonalSolver(true);
    beamformingMex = which('harbut.internal.beamformingCpp');
    if isempty(beamformingMex) || ~endsWith(beamformingMex, ['.' mexext])
        error('harbut:beamformingMexMissing', ...
            ['harbut.internal.beamformingCpp MEX was not found. Build it ', ...
             'with harbut.buildMex before generating or comparing the ', ...
             'regression reference.']);
    end

    if nargin < 1
        inputs = makeInputs();
    end

    oldFigureVisibility = get(groot, 'DefaultFigureVisible');
    cleanup = onCleanup(@() set(groot, 'DefaultFigureVisible', oldFigureVisibility)); %#ok<NASGU>
    set(groot, 'DefaultFigureVisible', 'off');

    %% TFT case
    tft = inputs.tft;
    centre = [mean(tft.gx), mean(tft.gy)];
    sources = [tft.sx(:), tft.sy(:)];
    receivers = [tft.rx(:), tft.ry(:)];
    dx = tft.gx(2) - tft.gx(1);

    distTrue = eikonal.eikonalField(1 ./ tft.trueVelocity, dx, centre, sources);
    distInc = eikonal.eikonalField(ones(size(tft.trueVelocity)) ./ tft.c0, ...
                           dx, centre, sources);

    tTrue = sampleTravelTimes(distTrue, tft.gx, tft.gy, receivers);
    tInc = sampleTravelTimes(distInc, tft.gx, tft.gy, receivers);
    tMat = tTrue - tInc;

    % The colocated source/receiver values carry no useful ray information.
    if numel(tft.sx) == numel(tft.rx) && ...
            max(abs(tft.sx(:) - tft.rx(:))) == 0 && ...
            max(abs(tft.sy(:) - tft.ry(:))) == 0
        tMat(1:size(tMat, 1)+1:end) = NaN;
    end

    outputs.tft = harbut.tftReconstruct(tMat, tft.c0, sources, receivers, ...
        tft.gx, tft.gy, tft.nIts, tft.gradFact, 0, 0, 0);
    outputs.tftInputTimes = tMat;

    %% General-array beamforming case
    bf = inputs.beamforming;
    outputs.beamformingHomogeneous = harbut.beamform( ...
        bf.kMat, bf.freq, bf.c0, bf.sx, bf.sy, bf.rx, bf.ry, ...
        bf.gx, bf.gy);

    outputs.beamformingBackground = harbut.beamform( ...
        bf.kMat, bf.freq, bf.c0, bf.sx, bf.sy, bf.rx, bf.ry, ...
        bf.gx, bf.gy, bf.backgroundVelocity, bf.gx, bf.gy);

    % Colocated sources and receivers exercise the two overlap-specific C++
    % kernels. Keep these separate from the general-array case above so a
    % later C++ refactor cannot accidentally leave an untested path.
    outputs.beamformingOverlapHomogeneous = harbut.beamform( ...
        bf.kMatOverlap, bf.freq, bf.c0, bf.sx, bf.sy, bf.sx, bf.sy, ...
        bf.gx, bf.gy);

    outputs.beamformingOverlapBackground = harbut.beamform( ...
        bf.kMatOverlap, bf.freq, bf.c0, bf.sx, bf.sy, bf.sx, bf.sy, ...
        bf.gx, bf.gy, bf.backgroundVelocity, bf.gx, bf.gy);

    %% BF -> diffraction-tomography filtering
    [outputs.dtHomogeneousVelocity, outputs.dtHomogeneousObject] = harbut.bfToDt( ...
        outputs.beamformingHomogeneous, bf.gx, bf.gy, ...
        bf.c0, bf.freq, bf.kLims);

    [outputs.dtBackgroundVelocity, outputs.dtBackgroundObject] = harbut.bfToDt( ...
        outputs.beamformingBackground, bf.gx, bf.gy, ...
        bf.c0, bf.freq, bf.kLims, bf.backgroundVelocity, bf.gx, bf.gy);

    %% TFT regularisation routines
    reg = inputs.regularisation;
    [outputs.regularisation.firstCost, outputs.regularisation.firstGradient] = ...
        harbut.internal.getGrad1st(reg.field, reg.dx);
    [outputs.regularisation.secondCost, outputs.regularisation.secondGradient] = ...
        harbut.internal.getGrad2nd(reg.field, reg.dx);
    [outputs.regularisation.tvCost, outputs.regularisation.tvGradient] = ...
        harbut.internal.getGradTotVar(reg.field);
end


function inputs = makeInputs()
    %% TFT input
    c0 = 1500;
    dx = 1.5e-3;
    gx = (-10:10) * dx;
    gy = (-10:10) * dx;
    [GX, GY] = ndgrid(gx, gy);

    trueVelocity = c0 + 30 * exp(-((GX - 2e-3).^2 + (GY + 1e-3).^2) / (5e-3)^2);

    nTrans = 12;
    alpha = (0:nTrans-1).' / nTrans * 2*pi;
    rArray = 12e-3;
    tx = rArray * cos(alpha);
    ty = rArray * sin(alpha);

    inputs.tft.c0 = c0;
    inputs.tft.gx = gx;
    inputs.tft.gy = gy;
    inputs.tft.sx = tx;
    inputs.tft.sy = ty;
    inputs.tft.rx = tx;
    inputs.tft.ry = ty;
    inputs.tft.trueVelocity = trueVelocity;
    inputs.tft.nIts = 3;
    inputs.tft.gradFact = 2;

    %% Beamforming input
    bfDx = 1.0e-3;
    % The eikonal distortion fields are computed on the beamforming grid,
    % so the source and receiver locations must lie inside that grid.
    % Keep a small margin outside the 12 mm transducer ring, matching the
    % convention used by the original HARBUT examples.
    bfGx = (-14:14) * bfDx;
    bfGy = (-14:14) * bfDx;
    [BGX, BGY] = ndgrid(bfGx, bfGy);

    nSrc = 12;
    nRec = 14;
    alphaSrc = (0:nSrc-1).' / nSrc * 2*pi;
    alphaRec = ((0:nRec-1).' + 0.37) / nRec * 2*pi;
    bfRadius = 12e-3;

    sx = bfRadius * cos(alphaSrc);
    sy = bfRadius * sin(alphaSrc);
    rx = bfRadius * cos(alphaRec);
    ry = bfRadius * sin(alphaRec);

    % A deterministic complex data matrix with receiver as the first
    % dimension and source as the second. Keep the scattering amplitude
    % small enough that the subsequent BF-to-DT conversion remains in the
    % physically meaningful velocity branch; this is a software regression
    % fixture rather than a scattering-model accuracy test.
    [rIndex, sIndex] = ndgrid(1:nRec, 1:nSrc);
    amplitude = 1e-4 * (1 + 0.1*cos(0.31*rIndex - 0.23*sIndex));
    phase = 0.17*rIndex + 0.11*sIndex + 0.013*rIndex.*sIndex;
    kMat = amplitude .* exp(1i*phase);

    % Separate deterministic square matrix for the colocated transducer
    % case. This drives the internal beamforming MEX through its overlap kernels rather
    % than the general source/receiver kernels.
    [rOverlap, sOverlap] = ndgrid(1:nSrc, 1:nSrc);
    overlapAmplitude = 8e-5 * (1 + 0.08*cos(0.27*rOverlap - 0.19*sOverlap));
    overlapPhase = 0.14*rOverlap + 0.09*sOverlap + ...
                   0.011*rOverlap.*sOverlap;
    kMatOverlap = overlapAmplitude .* exp(1i*overlapPhase);

    backgroundVelocity = c0 + 25 * exp(-((BGX + 1.5e-3).^2 + ...
                                          (BGY - 1.0e-3).^2) / (4.5e-3)^2);

    inputs.beamforming.c0 = c0;
    inputs.beamforming.freq = 150e3;
    inputs.beamforming.sx = sx;
    inputs.beamforming.sy = sy;
    inputs.beamforming.rx = rx;
    inputs.beamforming.ry = ry;
    inputs.beamforming.gx = bfGx;
    inputs.beamforming.gy = bfGy;
    inputs.beamforming.kMat = kMat;
    inputs.beamforming.kMatOverlap = kMatOverlap;
    inputs.beamforming.backgroundVelocity = backgroundVelocity;
    inputs.beamforming.kLims = [0.25 0.35 1.65 1.85];

    %% Regularisation input
    [RGX, RGY] = ndgrid((-4:4)*0.8e-3, (-3:3)*0.8e-3);
    inputs.regularisation.dx = 0.8e-3;
    inputs.regularisation.field = 1/c0 + ...
        2e-5*sin(240*RGX).*cos(190*RGY) + ...
        1e-5*(RGX/1e-3).^2 - 0.7e-5*(RGY/1e-3);
end


function tMat = sampleTravelTimes(travelTimes, gx, gy, receivers)
    nSources = size(travelTimes, 3);
    nReceivers = size(receivers, 1);
    tMat = zeros(nReceivers, nSources);

    for source = 1:nSources
        % Spatial fields use x as the first dimension. interp2 uses matrix
        % row/column ordering, hence the transpose at this interface only.
        tMat(:, source) = interp2(gx, gy, ...
            travelTimes(:, :, source).', receivers(:, 1), receivers(:, 2));
    end
end
