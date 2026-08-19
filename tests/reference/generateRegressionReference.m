function generateRegressionReference(outputFile)
%GENERATEREGRESSIONREFERENCE Freeze the current TFT/HARBUT MATLAB outputs.
%
% generateRegressionReference
% generateRegressionReference(outputFile)
%
% Run this once against the baseline implementation, before refactoring it,
% and commit the resulting MAT file together with this generator.

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(thisDir));
    if nargin < 1
        outputFile = fullfile(thisDir, 'harbut_regression_reference.mat');
    end

    [outputs, inputs] = harbutRegressionCases();

    metadata.generatedOn = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss Z'));
    metadata.matlabVersion = version;
    metadata.beamformingMex = which('harbut.internal.beamformingCpp');
    metadata.eikonalFieldMex = which('eikonal.eikonalField');
    metadata.rayProjectMex = which('eikonal.rayProject');
    [gitStatus, gitCommit] = system(sprintf('git -C "%s" rev-parse HEAD', repoRoot));
    if gitStatus == 0
        metadata.sourceCommit = strtrim(gitCommit);
    else
        metadata.sourceCommit = 'unknown';
    end

    save(outputFile, 'inputs', 'outputs', 'metadata', '-v7');

    fprintf('Saved HARBUT regression reference to:\n%s\n', outputFile);
    fprintf('harbut.internal.beamformingCpp: %s\n', metadata.beamformingMex);
    fprintf('eikonalField:   %s\n', metadata.eikonalFieldMex);
    fprintf('rayProject:     %s\n', metadata.rayProjectMex);
    fprintf('source commit:  %s\n', metadata.sourceCommit);
end
