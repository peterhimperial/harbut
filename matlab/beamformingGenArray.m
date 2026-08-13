function img = beamformingGenArray(kMat, freq, c0, sx, sy, rx, ry, ...
    gx, gy, bgC, bgGx, bgGy)
%BEAMFORMINGGENARRAY Beamform data from arbitrary source/receiver arrays.
%
% img = beamformingGenArray(kMat, freq, c0, sx, sy, rx, ry, gx, gy)
% img = beamformingGenArray(..., bgC, bgGx, bgGy)
%
% img
%     Complex beamformed field. The first dimension is x and the second
%     dimension is y.
%
% kMat
%     Complex scattering matrix, size (nReceivers, nSources).
%
% freq, c0
%     Frequency and homogeneous reference velocity.
%
% sx, sy, rx, ry
%     Source and receiver coordinates.
%
% gx, gy
%     Uniform reconstruction-grid coordinates. The C++ beamformer uses one
%     spatial increment for both dimensions, so x and y spacing must match.
%
% bgC, bgGx, bgGy
%     Optional background velocity field and its grid coordinates. bgC is
%     x-first, with size (numel(bgGx), numel(bgGy)). Eikonal travel-time
%     perturbations through this background are included in the steering.
%
% Requires the beamformingCpp MEX function. Distorted-background operation
% also requires eikonalField from the separate eikonal_solver package.
%
% Written by P. Huthwaite, June 2011.

    if nargin ~= 9 && nargin ~= 12
        error('harbut:beamformingGenArray:invalidNumInputs', ...
            'beamformingGenArray requires either 9 or 12 input arguments.');
    end

    if exist('beamformingCpp', 'file') ~= 3
        error('harbut:beamformingMexMissing', ...
            ['beamformingCpp MEX was not found. Build it with buildMex ', ...
             'before running beamformingGenArray.']);
    end

    validateattributes(freq, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    validateattributes(c0, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});

    sx = sx(:);
    sy = sy(:);
    rx = rx(:);
    ry = ry(:);

    validatePointCoordinates(sx, sy, 'source');
    validatePointCoordinates(rx, ry, 'receiver');

    nSrc = numel(sx);
    nRec = numel(rx);
    if ~isequal(size(kMat), [nRec, nSrc])
        error('harbut:beamformingGenArray:dataSize', ...
            'kMat must have size (nReceivers, nSources).');
    end

    [gx, gy, dx] = validateBeamformingGrid(gx, gy);
    npx = numel(gx);
    npy = numel(gy);
    centre = [mean(gx), mean(gy)];

    % The C++ beamformer estimates each transducer tangent from neighbouring
    % array elements, so both arrays must be ordered consistently around the
    % reconstruction region. Preserve the historical angular ordering.
    [sx, sy, sourceOrder] = sortArrayAroundCentre(sx, sy, centre, 'sources');
    [rx, ry, receiverOrder] = sortArrayAroundCentre(rx, ry, centre, 'receivers');
    kMat = kMat(receiverOrder, sourceOrder);

    % Missing or invalid measurements carry no contribution to the image.
    kMat(~isfinite(kMat)) = 0;

    if nargin == 9
        img = beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, ...
            npx, npy, dx, centre(1), centre(2), [], 0);
        return
    end

    requireEikonalSolver(false);
    validateBackground(bgC, bgGx, bgGy);

    [GX, GY] = ndgrid(gx, gy);
    backgroundVelocity = interp2(bgGy, bgGx, bgC, GY, GX, '*linear', c0);
    backgroundSlowness = 1 ./ backgroundVelocity;
    referenceSlowness = ones(size(backgroundVelocity)) ./ c0;

    sources = [sx, sy];
    receivers = [rx, ry];

    sourceTravelTimes = eikonalField(backgroundSlowness, dx, centre, sources);
    sourceReferenceTimes = eikonalField(referenceSlowness, dx, centre, sources);
    sourceDistortion = sourceTravelTimes - sourceReferenceTimes;

    if isequal(sources, receivers)
        % Avoid two identical eikonal calculations for a colocated array.
        receiverDistortion = sourceDistortion;
    else
        receiverTravelTimes = eikonalField(backgroundSlowness, dx, centre, receivers);
        receiverReferenceTimes = eikonalField(referenceSlowness, dx, centre, receivers);
        receiverDistortion = receiverTravelTimes - receiverReferenceTimes;
    end

    % beamformingCpp owns the numerical overlap decision. Supplying both
    % fields keeps that decision in one place; for an overlapping array the
    % MEX uses the source distortion field and ignores the duplicate input.
    img = beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, ...
        npx, npy, dx, centre(1), centre(2), [], 0, ...
        sourceDistortion, receiverDistortion);
end


function validatePointCoordinates(x, y, label)
    if numel(x) ~= numel(y) || isempty(x)
        error('harbut:beamformingGenArray:coordinateSize', ...
            '%s x and y coordinates must be non-empty vectors of equal length.', ...
            label);
    end

    if ~isreal(x) || ~isreal(y) || any(~isfinite(x)) || any(~isfinite(y))
        error('harbut:beamformingGenArray:invalidCoordinates', ...
            '%s coordinates must be finite real values.', label);
    end
end


function [gx, gy, dx] = validateBeamformingGrid(gx, gy)
    if ~isvector(gx) || ~isvector(gy) || numel(gx) < 2 || numel(gy) < 2
        error('harbut:beamformingGenArray:gridSize', ...
            'gx and gy must each contain at least two grid coordinates.');
    end

    gx = gx(:).';
    gy = gy(:).';
    if ~isreal(gx) || ~isreal(gy) || any(~isfinite(gx)) || any(~isfinite(gy))
        error('harbut:beamformingGenArray:invalidGrid', ...
            'gx and gy must contain finite real coordinates.');
    end

    dxValues = diff(gx);
    dyValues = diff(gy);
    dx = dxValues(1);
    dy = dyValues(1);

    if dx <= 0 || dy <= 0
        error('harbut:beamformingGenArray:gridOrder', ...
            'gx and gy must be strictly increasing.');
    end

    tolerance = 1e-9 * max(dx, dy);
    if max(abs(dxValues - dx)) > tolerance || ...
            max(abs(dyValues - dy)) > tolerance || abs(dx - dy) > tolerance
        error('harbut:beamformingGenArray:gridSpacing', ...
            'gx and gy must be uniformly spaced with the same grid spacing.');
    end
end


function [x, y, order] = sortArrayAroundCentre(x, y, centre, label)
    relativePosition = (x - centre(1)) + 1i * (y - centre(2));
    angles = angle(relativePosition ./ relativePosition(1));

    if issorted(angles)
        order = (1:numel(x)).';
        return
    end

    fprintf('Warning: %s are not in correct order - sorting\n', label);
    [~, order] = sort(angles);
    x = x(order);
    y = y(order);
end


function validateBackground(bgC, bgGx, bgGy)
    if ~isvector(bgGx) || ~isvector(bgGy) || ...
            ~isequal(size(bgC), [numel(bgGx), numel(bgGy)])
        error('harbut:beamformingGenArray:backgroundSize', ...
            'bgC must have size (numel(bgGx), numel(bgGy)).');
    end

    if ~isreal(bgC) || any(~isfinite(bgC(:))) || any(bgC(:) <= 0)
        error('harbut:beamformingGenArray:invalidBackground', ...
            'bgC must contain finite positive real velocities.');
    end
end
