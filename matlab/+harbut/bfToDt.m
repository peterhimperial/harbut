function [dtVel, dtImg] = bfToDt(bfImg, gx, gy, c0, freq, kLims, ...
    bgC, bgGx, bgGy)
%BFTODT Convert a beamformed field to a diffraction-tomography image.
%
% [dtVel, dtImg] = harbut.bfToDt(bfImg, gx, gy, c0, freq, kLims)
% [dtVel, dtImg] = harbut.bfToDt(..., bgC, bgGx, bgGy)
%
% dtVel
%     Reconstructed velocity field. The first dimension is x and the second
%     dimension is y.
%
% dtImg
%     Diffraction-tomography object function O_delta.
%
% bfImg
%     Complex beamformed field, size (numel(gx), numel(gy)). Spatial arrays
%     are x-first throughout this package.
%
% gx, gy
%     Uniform reconstruction-grid coordinates. The historical filter uses a
%     single spatial increment, so x and y spacing must match.
%
% c0, freq
%     Homogeneous reference velocity and operating frequency.
%
% kLims
%     Radial filter limits normalised by k0. Two values [k1 k2] define a
%     low-pass taper from one to zero. Four values [k1 k2 k3 k4] define a
%     band-pass filter with a rising taper k1->k2 and falling taper k3->k4.
%
% bgC, bgGx, bgGy
%     Optional background velocity field and its grid coordinates. bgC is
%     x-first, size (numel(bgGx), numel(bgGy)). The background object
%     function is added after filtering the beamformed field.
%
% The nonzero replacement used at the zero-wavenumber filter sample is a
% historical part of HARBUT and is intentionally retained here.
%
% Written by P. Huthwaite, June 2011.
% Updated February 2012 (PH): renamed from the circular-array version.

    if nargin ~= 6 && nargin ~= 9
        error('harbut:bfToDt:invalidNumInputs', ...
            'harbut.bfToDt requires either 6 or 9 input arguments.');
    end

    validateattributes(c0, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    validateattributes(freq, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});

    [gx, gy, dx] = validateGrid(gx, gy);
    if ~isequal(size(bfImg), [numel(gx), numel(gy)])
        error('harbut:bfToDt:imageSize', ...
            'bfImg must have size (numel(gx), numel(gy)).');
    end

    validateFilterLimits(kLims);
    kLims = kLims(:).';

    bfImg(~isfinite(bfImg)) = 0;

    nx = numel(gx);
    ny = numel(gy);
    dkx = 2*pi / (dx * nx);
    dky = 2*pi / (dx * ny);
    kx = fftWavenumbers(nx, dkx);
    ky = fftWavenumbers(ny, dky);

    k0 = 2*pi*freq/c0;
    [KX, KY] = ndgrid(kx, ky);
    KR = sqrt(KX.^2 + KY.^2);

    radialWindow = makeRadialWindow(KR / k0, kLims);

    % Fourier-diffraction filter. Values above |k|=2k0 are formally complex;
    % the radial window normally suppresses this region, matching the
    % historical implementation.
    filter = -k0 * KR .* sqrt(1 - (KR/(2*k0)).^2) / (8*pi^2);
    filter(~isfinite(filter)) = 0;

    % KR=0 would otherwise give a zero filter value. The original HARBUT
    % implementation replaces that one sample using a small representative
    % radial wavenumber. Preserve that convention exactly.
    dkr = sqrt(dkx^2 + dky^2);
    kr1 = 0.2 * dkr;
    filter(1, 1) = -k0 * kr1 * sqrt(1 - (kr1/(2*k0))^2) / (8*pi^2);

    filteredSpectrum = fft2(bfImg) .* filter .* radialWindow;
    filteredSpectrum(~isfinite(filteredSpectrum)) = 0;
    dtImg = ifft2(filteredSpectrum);

    if nargin == 9
        validateBackground(bgC, bgGx, bgGy);
        [GX, GY] = ndgrid(gx, gy);
        bgResamp = interp2(bgGy, bgGx, bgC, GY, GX, '*linear', c0);
        backgroundObject = k0^2 * ((c0 ./ bgResamp).^2 - 1);
    else
        backgroundObject = 0;
    end

    dtVel = c0 ./ real(sqrt(real(dtImg + backgroundObject) / k0^2 + 1));
end


function [gx, gy, dx] = validateGrid(gx, gy)
    if ~isvector(gx) || ~isvector(gy) || numel(gx) < 2 || numel(gy) < 2
        error('harbut:bfToDt:gridSize', ...
            'gx and gy must each contain at least two grid coordinates.');
    end

    gx = gx(:).';
    gy = gy(:).';
    if ~isreal(gx) || ~isreal(gy) || any(~isfinite(gx)) || any(~isfinite(gy))
        error('harbut:bfToDt:invalidGrid', ...
            'gx and gy must contain finite real coordinates.');
    end

    dxValues = diff(gx);
    dyValues = diff(gy);
    dx = dxValues(1);
    dy = dyValues(1);

    if dx <= 0 || dy <= 0
        error('harbut:bfToDt:gridOrder', ...
            'gx and gy must be strictly increasing.');
    end

    tolerance = 1e-9 * max(dx, dy);
    if max(abs(dxValues - dx)) > tolerance || ...
            max(abs(dyValues - dy)) > tolerance || abs(dx - dy) > tolerance
        error('harbut:bfToDt:gridSpacing', ...
            'gx and gy must be uniformly spaced with the same grid spacing.');
    end
end


function values = fftWavenumbers(n, dk)
    halfN = round(n/2);
    values = (0:n-1) * dk;
    values(n:-1:halfN+1) = -(1:(n-halfN)) * dk;
end


function window = makeRadialWindow(normalisedKr, kLims)
    if numel(kLims) == 2
        window = cosineLowPass(normalisedKr, kLims(1), kLims(2));
        return
    end

    lowPass = cosineLowPass(normalisedKr, kLims(3), kLims(4));
    highPass = 1 - cosineLowPass(normalisedKr, kLims(1), kLims(2));
    window = lowPass .* highPass;
end


function window = cosineLowPass(values, taperStart, taperEnd)
    window = 0.5 * (1 + cos(pi * (values - taperStart) / ...
        (taperEnd - taperStart)));
    window(values < taperStart) = 1;
    window(values >= taperEnd) = 0;
end


function validateFilterLimits(kLims)
    if ~isnumeric(kLims) || ~isreal(kLims) || ...
            any(~isfinite(kLims(:))) || ...
            ~(numel(kLims) == 2 || numel(kLims) == 4)
        error('harbut:bfToDt:filterLimits', ...
            'kLims must contain either two or four finite real values.');
    end

    values = kLims(:).';
    if any(values < 0) || values(1) >= values(2) || ...
            (numel(values) == 4 && ...
             (values(3) >= values(4) || values(2) > values(3)))
        error('harbut:bfToDt:filterLimits', ...
            ['Filter limits must be non-negative and ordered as ', ...
             '[k1 k2] or [k1 k2 k3 k4] with k1<k2<=k3<k4.']);
    end
end


function validateBackground(bgC, bgGx, bgGy)
    if ~isvector(bgGx) || ~isvector(bgGy) || ...
            ~isequal(size(bgC), [numel(bgGx), numel(bgGy)])
        error('harbut:bfToDt:backgroundSize', ...
            'bgC must have size (numel(bgGx), numel(bgGy)).');
    end

    if ~isreal(bgC) || any(~isfinite(bgC(:))) || any(bgC(:) <= 0) || ...
            any(~isfinite(bgGx(:))) || any(~isfinite(bgGy(:)))
        error('harbut:bfToDt:invalidBackground', ...
            'Background grid values must be finite and velocities positive.');
    end
end
