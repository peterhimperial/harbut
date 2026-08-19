function thickness = thicknessFromPhaseVelocity(phaseVelocity, frequency, mode, thicknessBounds, varargin)
%THICKNESSFROMPHASEVELOCITY Invert phase velocity on a bounded mode branch.
%
% thickness = harbut.guidedWave.thicknessFromPhaseVelocity(phaseVelocity, ...
%     frequency, mode, [minThickness maxThickness], ...
%     'E', E, 'nu', nu, 'rho', rho)
%
% Optional name-value arguments:
%   'nSamples'  Number of points in the inversion lookup (default 201).
%   'clip'      Clip out-of-range velocities to the supplied thickness bounds
%               instead of returning NaN (default false).
%
% The phase-velocity curve must be monotonic over thicknessBounds. Narrow the
% bounds if necessary to choose a single physical branch explicitly.

    thickness = thicknessFromVelocity(phaseVelocity, frequency, mode, ...
        thicknessBounds, 'phase', varargin{:});
end
