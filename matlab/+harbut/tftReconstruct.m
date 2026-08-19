function velocity = tftReconstruct(tMat, c0, sources, receivers, gx, gy, ...
    nIts, gradFact, epsTV, eps1, eps2, bgC, bgGx, bgGy)
%TFTRECONSTRUCT Perform bent-ray time-of-flight tomography using point arrays.
%
% velocity = harbut.tftReconstruct(tMat, c0, sources, receivers, gx, gy, ...
%     nIts, gradFact, epsTV, eps1, eps2)
% velocity = harbut.tftReconstruct(..., bgC, bgGx, bgGy)
%
% sources, receivers
%     Point arrays with shape (n, 2), one [x y] pair per row.
%
% tMat
%     Relative arrival-time matrix, size (nReceivers, nSources). NaN entries
%     are ignored by the underlying inversion.
%
% epsTV, eps1, eps2
%     Total-variation, first-derivative and second-derivative regularisation
%     weights respectively.
%
% bgC, bgGx, bgGy
%     Optional initial background velocity field and its grid coordinates.
%
% This is the point-array public wrapper around harbut.internal.timeOfFlight
% implementation. Spatial fields remain x-first.

    if nargin ~= 11 && nargin ~= 14
        error('harbut:tftReconstruct:invalidNumInputs', ...
            'harbut.tftReconstruct requires either 11 or 14 input arguments.');
    end

    sources = validatePoints(sources, 'sources');
    receivers = validatePoints(receivers, 'receivers');

    if ~isequal(size(tMat), [size(receivers, 1), size(sources, 1)])
        error('harbut:tftReconstruct:dataSize', ...
            'tMat must have size (nReceivers, nSources).');
    end

    if nargin == 11
        velocity = harbut.internal.timeOfFlight(tMat, c0, ...
            sources(:, 1), sources(:, 2), receivers(:, 1), receivers(:, 2), ...
            gx, gy, nIts, gradFact, epsTV, eps1, eps2);
    else
        velocity = harbut.internal.timeOfFlight(tMat, c0, ...
            sources(:, 1), sources(:, 2), receivers(:, 1), receivers(:, 2), ...
            gx, gy, nIts, gradFact, epsTV, eps1, eps2, bgC, bgGx, bgGy);
    end
end


function points = validatePoints(points, name)
    if ~isnumeric(points) || ~isreal(points) || ndims(points) ~= 2 || ...
            size(points, 2) ~= 2 || isempty(points) || ...
            any(~isfinite(points(:)))
        error('harbut:tftReconstruct:points', ...
            '%s must have shape (n, 2) with finite real [x y] rows.', name);
    end
end
