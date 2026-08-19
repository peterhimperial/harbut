function stats = diagnoseOptionalEikonalDependency()
%DIAGNOSEOPTIONALEIKONALDEPENDENCY Check reduced operation without eikonal.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));

    gx = (-2:2) * 1e-3;
    gy = gx;
    points = [-2e-3 0; 0 2e-3; 2e-3 0];
    kMat = zeros(3, 3);
    c0 = 1500;
    freq = 1e6;

    eikonalPaths = eikonalMatlabPaths();
    cleanup = onCleanup(@() restorePaths(eikonalPaths)); %#ok<NASGU>
    for index = 1:numel(eikonalPaths)
        rmpath(eikonalPaths{index});
    end
    clear('eikonal.eikonalField', 'eikonal.rayProject');
    rehash;

    [velocity, object, beamformed] = harbut.reconstruct( ...
        kMat, freq, c0, points, points, gx, gy, [0 1e4]);
    assert(all(velocity(:) == c0));
    assert(all(object(:) == 0));
    assert(all(beamformed(:) == 0));
    stats.homogeneousPassed = true;

    stats.tftError = captureDependencyError(@() harbut.tftReconstruct( ...
        zeros(3, 3), c0, points, points, gx, gy, 0, 2, 0, 0, 0));

    [X, Y] = ndgrid(gx, gy);
    background = c0 + 10 * exp(-(X.^2 + Y.^2) / 1e-6);
    stats.backgroundError = captureDependencyError(@() harbut.reconstruct( ...
        kMat, freq, c0, points, points, gx, gy, [0 1e4], ...
        background, gx, gy));

    fprintf('Optional eikonal dependency checks passed.\n');
end

function paths = eikonalMatlabPaths()
    functions = {'eikonal.eikonalField', 'eikonal.rayProject'};
    paths = {};
    for index = 1:numel(functions)
        resolved = which(functions{index});
        if ~isempty(resolved)
            matlabPath = fileparts(fileparts(resolved));
            if ~ismember(matlabPath, paths)
                paths{end+1} = matlabPath; %#ok<AGROW>
            end
        end
    end
end

function message = captureDependencyError(operation)
    try
        operation();
        error('harbut:test:missingDependencyAccepted', ...
            'An eikonal-dependent operation unexpectedly succeeded.');
    catch errorInfo
        assert(strcmp(errorInfo.identifier, 'harbut:eikonalSolverMissing'), ...
            'Unexpected error identifier: %s', errorInfo.identifier);
        assert(contains(errorInfo.message, 'separately maintained eikonal_solver'));
        assert(contains(errorInfo.message, ...
            'homogeneous-background diffraction tomography remains available'));
        message = errorInfo.message;
    end
end

function restorePaths(paths)
    for index = numel(paths):-1:1
        addpath(paths{index});
    end
    rehash;
end
