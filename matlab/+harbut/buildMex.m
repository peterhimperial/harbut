function buildMex()
%BUILDMEX Build the internal beamforming MEX file.
%
% Eigen is a header-only dependency. Set EIGEN3_INCLUDE_DIR to the directory
% containing Eigen/Core, or install Eigen in a standard system location.
%
% Linux (Ubuntu/Debian):
%   sudo apt install libeigen3-dev
%
% The numerical implementation lives in src/beamformingCore.cpp; this
% function builds that core together with the thin MATLAB gateway.

    packageDir = fileparts(mfilename('fullpath'));
    matlabDir = fileparts(packageDir);
    repoRoot = fileparts(matlabDir);
    srcDir = fullfile(repoRoot, 'src');
    gatewayDir = fullfile(packageDir, '+internal');
    gatewaySource = fullfile(gatewayDir, 'beamformingCpp.cpp');
    eigenDir = findEigenInclude(repoRoot);

    includeEigen = ['-I' eigenDir];
    includeCore = ['-I' srcDir];
    coreSource = fullfile(srcDir, 'beamformingCore.cpp');
    clear('harbut.internal.beamformingCpp');

    if ispc
        mex('-R2017b', ...
            'COMPFLAGS=$COMPFLAGS /std:c++17 /openmp', ...
            includeEigen, includeCore, ...
            gatewaySource, coreSource, ...
            '-outdir', gatewayDir, '-output', 'beamformingCpp');
    elseif isunix && ~ismac
        mex('-R2017b', ...
            'CXXFLAGS=$CXXFLAGS -std=c++17 -fopenmp -pedantic', ...
            'LDFLAGS=$LDFLAGS -fopenmp', ...
            includeEigen, includeCore, ...
            gatewaySource, coreSource, ...
            '-outdir', gatewayDir, '-output', 'beamformingCpp');
    else
        error('harbut:buildMex:unsupportedPlatform', ...
            ['Automatic OpenMP build flags are currently provided for ', ...
             'Windows and Linux only.']);
    end
    rehash;
end


function eigenDir = findEigenInclude(repoRoot)
    candidates = {};

    envDir = getenv('EIGEN3_INCLUDE_DIR');
    if ~isempty(envDir)
        candidates{end+1} = envDir; %#ok<AGROW>
    end

    % Retain compatibility with the historical repository layout.
    candidates{end+1} = fullfile(repoRoot, 'matlab', 'eigen3');

    if isunix
        candidates{end+1} = '/usr/include/eigen3';
        candidates{end+1} = '/usr/local/include/eigen3';
    end

    for k = 1:numel(candidates)
        candidate = candidates{k};
        if exist(fullfile(candidate, 'Eigen', 'Core'), 'file') == 2
            eigenDir = candidate;
            return
        end
    end

    error('harbut:buildMex:eigenMissing', ...
        ['Eigen was not found. Set EIGEN3_INCLUDE_DIR to the directory ', ...
         'containing Eigen/Core. On Ubuntu/Debian, install ', ...
         'libeigen3-dev.']);
end
