function result = guidedWaveBackgroundExample(doPlot)
%GUIDEDWAVEBACKGROUNDEXAMPLE Demonstrate A0 velocity/thickness mappings.
%
% result = guidedWaveBackgroundExample()
% result = guidedWaveBackgroundExample(false)
%
% This demonstrates group velocity -> thickness -> phase velocity for a
% TFT/HARBUT workflow and phase velocity -> thickness for an FWI-style result.
% It does not run HARBUT itself and nothing in harbut.reconstruct calls these
% mappings.

    if nargin < 1
        doPlot = true;
    end

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    addpath(fullfile(repoRoot, 'matlab'));

    E = 70e9;
    nu = 0.33;
    rho = 2700;
    frequency = 50e3;

    gx = linspace(-20e-3, 20e-3, 41);
    gy = linspace(-20e-3, 20e-3, 41);
    [X, Y] = ndgrid(gx, gy);
    trueThickness = 10e-3 - 2e-3*exp(-(X/7e-3).^2-(Y/7e-3).^2);

    [~, measuredGroupVelocity] = harbut.guidedWave.velocities( ...
        frequency, trueThickness, 'A0', 'E', E, 'nu', nu, 'rho', rho);
    recoveredThickness = harbut.guidedWave.thicknessFromGroupVelocity( ...
        measuredGroupVelocity, frequency, 'A0', [7e-3 11e-3], ...
        'E', E, 'nu', nu, 'rho', rho);
    [harbutPhaseVelocity, ~] = harbut.guidedWave.velocities( ...
        frequency, recoveredThickness, 'A0', 'E', E, 'nu', nu, 'rho', rho);

    % The inverse phase mapping is useful after an acoustic FWI reconstruction.
    thicknessFromPhase = harbut.guidedWave.thicknessFromPhaseVelocity( ...
        harbutPhaseVelocity, frequency, 'A0', [7e-3 11e-3], ...
        'E', E, 'nu', nu, 'rho', rho);

    result.trueThickness = trueThickness;
    result.groupVelocity = measuredGroupVelocity;
    result.thickness = recoveredThickness;
    result.phaseVelocity = harbutPhaseVelocity;
    result.thicknessFromPhase = thicknessFromPhase;
    result.gx = gx;
    result.gy = gy;

    if doPlot
        plotField(gx, gy, measuredGroupVelocity, 'A0 group velocity (m/s)');
        plotField(gx, gy, recoveredThickness*1e3, 'Recovered thickness (mm)');
        plotField(gx, gy, harbutPhaseVelocity, 'A0 phase velocity for HARBUT (m/s)');
    end
end


function plotField(gx, gy, field, plotTitle)
    figure
    imagesc(gx*1e3, gy*1e3, field.')
    axis xy image
    xlabel('x (mm)')
    ylabel('y (mm)')
    title(plotTitle)
    colorbar
end
