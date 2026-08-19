function stats = diagnoseHarbutWrapper()
%DIAGNOSEHARBUTWRAPPER Check the point-array HARBUT convenience interface.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));
    addpath(fullfile(repoRoot, 'tests', 'reference'));

    referenceFile = fullfile(repoRoot, 'tests', 'reference', ...
        'harbut_regression_reference.mat');
    reference = load(referenceFile, 'inputs');
    bf = reference.inputs.beamforming;
    sources = [bf.sx(:), bf.sy(:)];
    receivers = [bf.rx(:), bf.ry(:)];

    fprintf('HARBUT wrapper diagnostics\n');

    [velocity, object, beamformed] = harbut.reconstruct( ...
        bf.kMat, bf.freq, bf.c0, sources, receivers, bf.gx, bf.gy, bf.kLims);
    manualBeam = harbut.beamform(bf.kMat, bf.freq, bf.c0, ...
        bf.sx, bf.sy, bf.rx, bf.ry, bf.gx, bf.gy);
    [manualVelocity, manualObject] = harbut.bfToDt(manualBeam, bf.gx, bf.gy, ...
        bf.c0, bf.freq, bf.kLims);

    stats.homogeneousBeam = max(abs(beamformed(:) - manualBeam(:)));
    stats.homogeneousObject = max(abs(object(:) - manualObject(:)));
    stats.homogeneousVelocity = max(abs(velocity(:) - manualVelocity(:)));

    [velocityBg, objectBg, beamformedBg] = harbut.reconstruct( ...
        bf.kMat, bf.freq, bf.c0, sources, receivers, bf.gx, bf.gy, bf.kLims, ...
        bf.backgroundVelocity, bf.gx, bf.gy);
    manualBeamBg = harbut.beamform(bf.kMat, bf.freq, bf.c0, ...
        bf.sx, bf.sy, bf.rx, bf.ry, bf.gx, bf.gy, ...
        bf.backgroundVelocity, bf.gx, bf.gy);
    [manualVelocityBg, manualObjectBg] = harbut.bfToDt(manualBeamBg, bf.gx, bf.gy, ...
        bf.c0, bf.freq, bf.kLims, bf.backgroundVelocity, bf.gx, bf.gy);

    stats.backgroundBeam = max(abs(beamformedBg(:) - manualBeamBg(:)));
    stats.backgroundObject = max(abs(objectBg(:) - manualObjectBg(:)));
    stats.backgroundVelocity = max(abs(velocityBg(:) - manualVelocityBg(:)));

    fprintf('Homogeneous: beam %.3g, object %.3g, velocity %.3g\n', ...
        stats.homogeneousBeam, stats.homogeneousObject, stats.homogeneousVelocity);
    fprintf('Background:  beam %.3g, object %.3g, velocity %.3g\n', ...
        stats.backgroundBeam, stats.backgroundObject, stats.backgroundVelocity);

    values = [stats.homogeneousBeam, stats.homogeneousObject, ...
        stats.homogeneousVelocity, stats.backgroundBeam, ...
        stats.backgroundObject, stats.backgroundVelocity];
    assert(all(values == 0), ...
        'harbut.reconstruct differs from the underlying two-stage calculation.');

    fprintf('HARBUT wrapper checks passed.\n');
end
