function thickness = thicknessFromGroupVelocity(groupVelocity, frequency, mode, thicknessBounds, varargin)
%THICKNESSFROMGROUPVELOCITY Invert group velocity on a bounded mode branch.
%
% thickness = harbut.guidedWave.thicknessFromGroupVelocity(groupVelocity, ...
%     frequency, mode, [minThickness maxThickness], ...
%     'E', E, 'nu', nu, 'rho', rho)
%
% Optional name-value arguments:
%   'nSamples'  Number of points in the inversion lookup (default 201).
%   'clip'      Clip out-of-range velocities to the supplied thickness bounds
%               instead of returning NaN (default false).
%
% The group-velocity curve must be monotonic over thicknessBounds. Narrow the
% bounds if necessary to choose a single physical branch explicitly.

    thickness = thicknessFromVelocity(groupVelocity, frequency, mode, ...
        thicknessBounds, 'group', varargin{:});
end
