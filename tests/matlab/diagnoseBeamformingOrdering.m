function stats = diagnoseBeamformingOrdering()
%DIAGNOSEBEAMFORMINGORDERING Check coordinate/data permutation invariance.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));
    addpath(fullfile(repoRoot, 'tests', 'reference'));

    referenceFile = fullfile(repoRoot, 'tests', 'reference', ...
        'harbut_regression_reference.mat');
    reference = load(referenceFile, 'inputs');
    bf = reference.inputs.beamforming;

    baseline = beamformingGenArray(bf.kMat, bf.freq, bf.c0, ...
        bf.sx, bf.sy, bf.rx, bf.ry, bf.gx, bf.gy);

    sourceOrder = [4 1 9 2 12 6 3 11 8 5 10 7];
    receiverOrder = [6 1 12 3 9 14 2 10 5 13 8 4 11 7];
    permuted = beamformingGenArray( ...
        bf.kMat(receiverOrder, sourceOrder), bf.freq, bf.c0, ...
        bf.sx(sourceOrder), bf.sy(sourceOrder), ...
        bf.rx(receiverOrder), bf.ry(receiverOrder), bf.gx, bf.gy);

    stats.maxDifference = max(abs(permuted(:) - baseline(:)));
    tolerance = 5e-6 * max(abs(baseline(:))) + 1e-6;
    fprintf('Beamforming input-order max difference = %.6g\n', ...
        stats.maxDifference);
    assert(stats.maxDifference <= tolerance, ...
        'Beamforming result changed when coordinates/data were permuted together.');
    fprintf('Beamforming ordering check passed.\n');
end
