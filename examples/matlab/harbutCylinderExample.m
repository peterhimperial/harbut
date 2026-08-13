function result = harbutCylinderExample(doPlot)
%HARBUTCYLINDEREXAMPLE Reconstruct an analytic circular-cylinder data set.
%
% result = harbutCylinderExample()
% result = harbutCylinderExample(false)
%
% This is the principal physical HARBUT example. It generates synthetic
% frequency-domain data for a fluid cylinder in a circular colocated array,
% obtains a bent-ray TFT background from the phase delays, and then performs
% background-corrected HARBUT reconstruction.
%
% The analytic circular-array cylinder generator is used because it exploits
% the symmetry of this particular forward problem. cylArbArray provides the
% corresponding generator for arbitrary source/receiver arrays or an
% off-centre cylinder.
%
% The separate eikonal_solver MATLAB package must be on the MATLAB path.

    if nargin < 1
        doPlot = true;
    end

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    addpath(fullfile(repoRoot, 'matlab'));
    requireEikonalSolver(true);

    %% Physical model and circular array.
    c0 = 1500;
    rho0 = 1000;
    freq = 1.5e6;

    cylinderRadius = 5e-3;
    cylinderVelocity = 1550;
    cylinderDensity = 1000;
    cylinderAttenuation = 0;

    arrayRadius = 20e-3;
    nTransducers = 256;
    alpha = (0:nTransducers-1).' / nTransducers * 2*pi;
    sources = arrayRadius * [cos(alpha), sin(alpha)];
    receivers = sources;

    %% Analytic frequency-domain data.
    kMatScattered = cylCircArray( ...
        c0, cylinderVelocity, rho0, cylinderDensity, cylinderAttenuation, ...
        cylinderRadius, arrayRadius, nTransducers, freq);

    kMatIncident = incidentFieldMatrix(sources, receivers, c0, freq);
    distance = pairDistances(sources, receivers);

    % Suppress the singular/large incident terms close to each source. This
    % follows the historical cylinder example; the resulting NaN self terms
    % in the phase-delay matrix are intentionally ignored by TFT.
    d2 = 0.1 * arrayRadius;
    d1 = 0.5 * d2;
    distanceWindow = 0.5 * (1 - cos(pi * (distance-d1) / (d2-d1)));
    distanceWindow(distance < d1) = 0;
    distanceWindow(distance > d2) = 1;
    kMatIncident = kMatIncident .* distanceWindow;

    kMatTotal = kMatScattered + kMatIncident;

    % For this low-contrast example the wrapped relative phase is sufficient
    % to construct synthetic travel-time perturbations.
    tMat = angle(kMatTotal ./ kMatIncident) / (2*pi*freq);

    %% Bent-ray TFT background.
    tftDx = 1e-3;
    nTftX = round(arrayRadius*2*1.1/tftDx/2)*2 + 1;
    nTftY = nTftX;
    tftGx = ((1:nTftX) - (nTftX+1)/2) * tftDx;
    tftGy = ((1:nTftY) - (nTftY+1)/2) * tftDx;

    backgroundVelocity = tftReconstruct( ...
        tMat, c0, sources, receivers, tftGx, tftGy, ...
        30, 2, 0, 0, 0);

    %% Background-corrected HARBUT.
    harbutDx = 0.25e-3;
    nHarbutX = round(arrayRadius*2*1.2/harbutDx/2)*2 + 1;
    nHarbutY = nHarbutX;
    gx = ((1:nHarbutX) - (nHarbutX+1)/2) * harbutDx;
    gy = ((1:nHarbutY) - (nHarbutY+1)/2) * harbutDx;

    kLims = [1.7 1.95];
    [velocity, object, beamformed] = harbutReconstruct( ...
        kMatTotal, freq, c0, sources, receivers, gx, gy, kLims, ...
        backgroundVelocity, tftGx, tftGy);

    % Taper the reconstruction outside the useful interior of the array.
    [GX, GY] = ndgrid(gx, gy);
    radius = sqrt(GX.^2 + GY.^2);
    r1 = 15e-3;
    r2 = 17e-3;
    interiorWindow = 0.5 * (1 + cos(pi * (radius-r1) / (r2-r1)));
    interiorWindow(radius < r1) = 1;
    interiorWindow(radius > r2) = 0;
    velocityTapered = velocity .* interiorWindow + c0 * (1-interiorWindow);

    result.velocity = velocity;
    result.velocityTapered = velocityTapered;
    result.object = object;
    result.beamformed = beamformed;
    result.backgroundVelocity = backgroundVelocity;
    result.tMat = tMat;
    result.kMatTotal = kMatTotal;
    result.kMatScattered = kMatScattered;
    result.sources = sources;
    result.receivers = receivers;
    result.gx = gx;
    result.gy = gy;
    result.tftGx = tftGx;
    result.tftGy = tftGy;
    result.trueCylinderRadius = cylinderRadius;
    result.trueCylinderVelocity = cylinderVelocity;

    if doPlot
        figure
        imagesc(1:nTransducers, 1:nTransducers, ...
            angle(kMatTotal ./ kMatIncident))
        axis image
        xlabel('Source')
        ylabel('Receiver')
        title('Relative phase of total field')
        colorbar

        plotVelocity(tftGx, tftGy, backgroundVelocity, ...
            'Bent-ray TFT background', []);
        plotVelocity(gx, gy, velocityTapered, ...
            'HARBUT cylinder reconstruction', [1495 1555]);
    end
end


function distance = pairDistances(sources, receivers)
    dx = receivers(:, 1) - sources(:, 1).';
    dy = receivers(:, 2) - sources(:, 2).';
    distance = sqrt(dx.^2 + dy.^2);
end


function kMat = incidentFieldMatrix(sources, receivers, c0, freq)
    k0 = 2*pi*freq/c0;
    distance = pairDistances(sources, receivers);
    kMat = -1i/4 * besselh(0, 1, k0*distance);
end


function plotVelocity(gx, gy, velocity, plotTitle, limits)
    figure
    imagesc(gx*1e3, gy*1e3, velocity.')
    axis xy image
    xlabel('x (mm)')
    ylabel('y (mm)')
    title(plotTitle)
    colorbar
    if ~isempty(limits)
        clim(limits)
    end
end
