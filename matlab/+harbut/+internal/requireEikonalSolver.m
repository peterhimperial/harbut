function requireEikonalSolver(requireRayProject)
%REQUIREEIKONALSOLVER Check that the eikonal_solver MEX functions are available.
%
% harbut.internal.requireEikonalSolver(false) requires eikonal.eikonalField.
% harbut.internal.requireEikonalSolver(true) also requires eikonal.rayProject.

    if nargin < 1
        requireRayProject = false;
    end

    if ~isMexFunction('eikonal.eikonalField')
        error('harbut:eikonalSolverMissing', ...
            dependencyMessage('eikonal.eikonalField'));
    end

    if requireRayProject && ~isMexFunction('eikonal.rayProject')
        error('harbut:eikonalSolverMissing', ...
            dependencyMessage('eikonal.rayProject'));
    end
end

function message = dependencyMessage(missingFunction)
    message = [missingFunction ' MEX was not found. This operation requires ', ...
        'the separately maintained eikonal_solver package. Build ', ...
        'eikonal_solver separately and add its matlab directory to the ', ...
        'MATLAB path. Ordinary homogeneous-background diffraction ', ...
        'tomography remains available without it.'];
end

function tf = isMexFunction(qualifiedName)
    resolved = which(qualifiedName);
    tf = ~isempty(resolved) && endsWith(resolved, ['.' mexext]);
end
