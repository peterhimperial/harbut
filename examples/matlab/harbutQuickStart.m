function result = harbutQuickStart(doPlot)
%HARBUTQUICKSTART Minimal maintained HARBUT API example.
%
% result = harbutQuickStart()
% result = harbutQuickStart(false)
%
% The deterministic scattering matrix below is a software/API fixture rather
% than a physical scattering benchmark. It keeps the example self-contained.

    if nargin < 1
        doPlot = true;
    end

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    addpath(fullfile(repoRoot, 'matlab'));

    c0 = 1500;
    freq = 150e3;
    dx = 1e-3;
    gx = (-14:14) * dx;
    gy = (-14:14) * dx;

    nSrc = 12;
    nRec = 14;
    radius = 12e-3;
    alphaSrc = (0:nSrc-1).' / nSrc * 2*pi;
    alphaRec = ((0:nRec-1).' + 0.37) / nRec * 2*pi;
    sources = radius * [cos(alphaSrc), sin(alphaSrc)];
    receivers = radius * [cos(alphaRec), sin(alphaRec)];

    [rIndex, sIndex] = ndgrid(1:nRec, 1:nSrc);
    amplitude = 1e-4 * (1 + 0.1*cos(0.31*rIndex - 0.23*sIndex));
    phase = 0.17*rIndex + 0.11*sIndex + 0.013*rIndex.*sIndex;
    kMat = amplitude .* exp(1i*phase);

    kLims = [0.25 0.35 1.65 1.85];
    [velocity, object, beamformed] = harbut.reconstruct( ...
        kMat, freq, c0, sources, receivers, gx, gy, kLims);

    result.velocity = velocity;
    result.object = object;
    result.beamformed = beamformed;
    result.gx = gx;
    result.gy = gy;
    result.sources = sources;
    result.receivers = receivers;
    result.kMat = kMat;

    if doPlot
        figure
        imagesc(gy*1e3, gx*1e3, abs(beamformed))
        axis image
        set(gca, 'YDir', 'normal')
        xlabel('y (mm)')
        ylabel('x (mm)')
        title('|beamformed field|')
        colorbar

        figure
        imagesc(gy*1e3, gx*1e3, velocity)
        axis image
        set(gca, 'YDir', 'normal')
        xlabel('y (mm)')
        ylabel('x (mm)')
        title('HARBUT velocity (m/s)')
        colorbar
    end
end
