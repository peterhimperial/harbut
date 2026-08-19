function stats = runAllTests()
%RUNALLTESTS Run HARBUT/TFT regression and numerical diagnostics.

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    addpath(fullfile(repoRoot, 'matlab'));
    addpath(thisDir);
    addpath(fullfile(repoRoot, 'tests', 'reference'));

    fprintf('\n=== Optional eikonal dependency ===\n');
    stats.optionalEikonal = diagnoseOptionalEikonalDependency;

    fprintf('\n=== Regularisation gradients ===\n');
    stats.regularisation = diagnoseRegularisationGradients;

    fprintf('\n=== Travel-time gradient ===\n');
    stats.travelTime = diagnoseTravelTimeGradient;

    fprintf('\n=== Beamforming MEX paths ===\n');
    stats.beamforming = diagnoseBeamformingMex;

    fprintf('\n=== Beamforming input ordering ===\n');
    stats.beamformingOrdering = diagnoseBeamformingOrdering;

    fprintf('\n=== Guided-wave utilities ===\n');
    stats.guidedWave = diagnoseGuidedWave;

    fprintf('\n=== BF-to-DT filter ===\n');
    stats.bfToDt = diagnoseBfToDt;

    fprintf('\n=== HARBUT wrapper ===\n');
    stats.harbutWrapper = diagnoseHarbutWrapper;

    fprintf('\n=== Frozen regression reference ===\n');
    stats.regression = compareRegressionReference;

    fprintf('\nAll HARBUT/TFT tests passed.\n');
end
