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
            ['eikonal.eikonalField MEX was not found. Build the separate ', ...
             'eikonal_solver repository and add its matlab directory ', ...
             'to the MATLAB path.']);
    end

    if requireRayProject && ~isMexFunction('eikonal.rayProject')
        error('harbut:eikonalSolverMissing', ...
            ['eikonal.rayProject MEX was not found. Build the separate ', ...
             'eikonal_solver repository and add its matlab directory ', ...
             'to the MATLAB path.']);
    end
end

function tf = isMexFunction(qualifiedName)
    resolved = which(qualifiedName);
    tf = ~isempty(resolved) && endsWith(resolved, ['.' mexext]);
end
