function requireEikonalSolver(requireRayProject)
%REQUIREEIKONALSOLVER Check that the eikonal_solver MEX functions are available.
%
% requireEikonalSolver(false) requires eikonalField.
% requireEikonalSolver(true) also requires rayProject.

    if nargin < 1
        requireRayProject = false;
    end

    if exist('eikonalField','file') ~= 3
        error('harbut:eikonalSolverMissing', ...
            ['eikonalField MEX was not found. Build the separate ', ...
             'eikonal_solver repository and add its matlab directory ', ...
             'to the MATLAB path.']);
    end

    if requireRayProject && exist('rayProject','file') ~= 3
        error('harbut:eikonalSolverMissing', ...
            ['rayProject MEX was not found. Build the separate ', ...
             'eikonal_solver repository and add its matlab directory ', ...
             'to the MATLAB path.']);
    end
end
