function [velocity, object, beamformed] = harbutReconstruct( ...
    kMat, freq, c0, sources, receivers, gx, gy, kLims, ...
    bgC, bgGx, bgGy)
%HARBUTRECONSTRUCT Perform the beamforming and diffraction-tomography stages.
%
% [velocity, object, beamformed] = harbutReconstruct( ...
%     kMat, freq, c0, sources, receivers, gx, gy, kLims)
% [velocity, object, beamformed] = harbutReconstruct(..., bgC, bgGx, bgGy)
%
% sources, receivers
%     Point arrays with shape (n, 2), one [x y] pair per row.
%
% kMat
%     Complex scattering matrix, size (nReceivers, nSources).
%
% gx, gy
%     Uniform reconstruction-grid coordinates. Spatial fields are x-first.
%
% kLims
%     Radial filter limits passed to bfToDt.
%
% bgC, bgGx, bgGy
%     Optional externally supplied background velocity model. HARBUT does
%     not generate this model automatically: callers may obtain it from TFT
%     or from any other mapping appropriate to the physical problem.
%
% velocity
%     Final HARBUT velocity image.
%
% object
%     Diffraction-tomography object function.
%
% beamformed
%     Complex beamformed field before diffraction filtering.

    if nargin ~= 8 && nargin ~= 11
        error('harbut:harbutReconstruct:invalidNumInputs', ...
            'harbutReconstruct requires either 8 or 11 input arguments.');
    end

    sources = validatePoints(sources, 'sources');
    receivers = validatePoints(receivers, 'receivers');

    if ~isequal(size(kMat), [size(receivers, 1), size(sources, 1)])
        error('harbut:harbutReconstruct:dataSize', ...
            'kMat must have size (nReceivers, nSources).');
    end

    if nargin == 8
        beamformed = beamformingGenArray(kMat, freq, c0, ...
            sources(:, 1), sources(:, 2), receivers(:, 1), receivers(:, 2), ...
            gx, gy);
        [velocity, object] = bfToDt(beamformed, gx, gy, c0, freq, kLims);
    else
        beamformed = beamformingGenArray(kMat, freq, c0, ...
            sources(:, 1), sources(:, 2), receivers(:, 1), receivers(:, 2), ...
            gx, gy, bgC, bgGx, bgGy);
        [velocity, object] = bfToDt(beamformed, gx, gy, c0, freq, kLims, ...
            bgC, bgGx, bgGy);
    end
end


function points = validatePoints(points, name)
    if ~isnumeric(points) || ~isreal(points) || ndims(points) ~= 2 || ...
            size(points, 2) ~= 2 || isempty(points) || ...
            any(~isfinite(points(:)))
        error('harbut:harbutReconstruct:points', ...
            '%s must have shape (n, 2) with finite real [x y] rows.', name);
    end
end
