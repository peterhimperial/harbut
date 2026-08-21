function stats = diagnoseBeamformingMex()
%DIAGNOSEBEAMFORMINGMEX Exercise all internal beamforming MEX execution paths.
%
% An all-ones directional beam pattern should be numerically equivalent to
% the non-directional calculation. This checks homogeneous/distorted and
% overlap/non-overlap kernels, including beam-selection branches that are
% not used by harbut.beamform's current public path.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));

    beamformingMex = which('harbut.internal.beamformingCpp');
    if isempty(beamformingMex) || ~endsWith(beamformingMex, ['.' mexext])
        error('harbut:beamformingMexMissing', ...
            ['harbut.internal.beamformingCpp MEX was not found. Run ', ...
             'harbut.buildMex first.']);
    end

    c0 = 1500;
    freq = 150e3;
    dx = 1.0e-3;
    nx = 13;
    ny = 11;
    cx = 0;
    cy = 0;

    nSrc = 8;
    nRec = 9;
    radius = 8e-3;
    srcAngle = (0:nSrc-1).' * 2*pi/nSrc;
    recAngle = ((0:nRec-1).' + 0.31) * 2*pi/nRec;
    sx = radius*cos(srcAngle);
    sy = radius*sin(srcAngle);
    rx = radius*cos(recAngle);
    ry = radius*sin(recAngle);

    [rIndex, sIndex] = ndgrid(1:nRec, 1:nSrc);
    kMat = (1 + 0.08*cos(0.29*rIndex - 0.21*sIndex)) .* ...
        exp(1i*(0.13*rIndex + 0.17*sIndex + 0.009*rIndex.*sIndex));

    [rOverlap, sOverlap] = ndgrid(1:nSrc, 1:nSrc);
    kMatOverlap = (1 + 0.06*cos(0.23*rOverlap - 0.18*sOverlap)) .* ...
        exp(1i*(0.11*rOverlap + 0.15*sOverlap + ...
                0.007*rOverlap.*sOverlap));

    [GX, GY] = ndgrid(((0:nx-1) - (nx-1)/2)*dx, ...
                      ((0:ny-1) - (ny-1)/2)*dx);
    distS = zeros(nx, ny, nSrc);
    distR = zeros(nx, ny, nRec);
    for k = 1:nSrc
        distS(:, :, k) = 1e-7 * (0.7*cos(90*GX + 0.23*k) + ...
                                  0.4*sin(75*GY - 0.17*k));
    end
    for k = 1:nRec
        distR(:, :, k) = 1e-7 * (0.6*cos(85*GX - 0.19*k) - ...
                                  0.5*sin(70*GY + 0.14*k));
    end

    % transAng uses abs(cross), so it lies in [0, pi/2]. Ninety-one
    % one-degree samples therefore cover the complete angular range.
    dTheta = pi/180;
    beamValues = ones(1, 91);

    stats.generalHomogeneous = compareCase('General homogeneous', ...
        harbut.internal.beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, ...
            nx, ny, dx, cx, cy, [], 0), ...
        harbut.internal.beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, ...
            nx, ny, dx, cx, cy, beamValues, dTheta));

    stats.generalDistorted = compareCase('General distorted', ...
        harbut.internal.beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, ...
            nx, ny, dx, cx, cy, [], 0, distS, distR), ...
        harbut.internal.beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, ...
            nx, ny, dx, cx, cy, beamValues, dTheta, distS, distR));

    stats.overlapHomogeneous = compareCase('Overlap homogeneous', ...
        harbut.internal.beamformingCpp(kMatOverlap, freq, c0, sx, sy, sx, sy, ...
            nx, ny, dx, cx, cy, [], 0), ...
        harbut.internal.beamformingCpp(kMatOverlap, freq, c0, sx, sy, sx, sy, ...
            nx, ny, dx, cx, cy, beamValues, dTheta));

    stats.overlapDistorted = compareCase('Overlap distorted', ...
        harbut.internal.beamformingCpp(kMatOverlap, freq, c0, sx, sy, sx, sy, ...
            nx, ny, dx, cx, cy, [], 0, distS), ...
        harbut.internal.beamformingCpp(kMatOverlap, freq, c0, sx, sy, sx, sy, ...
            nx, ny, dx, cx, cy, beamValues, dTheta, distS));

    assertCoreError(@() harbut.beamform(0, freq, c0, 0, 0, 0, 0, ...
        (-1:1)*dx, (-1:1)*dx), 'beamformingCpp:invalidArray');
    assertCoreError(@() harbut.beamform(zeros(2), freq, c0, ...
        [-dx; dx], [0; 0], [-dx; dx], [0; 0], ...
        (-1:1)*dx, (-1:1)*dx), 'beamformingCpp:invalidArray');
    duplicateX = [sx(1); sx(2); sx(2)];
    duplicateY = [sy(1); sy(2); sy(2)];
    assertCoreError(@() harbut.beamform(zeros(3), freq, c0, ...
        duplicateX, duplicateY, duplicateX, duplicateY, ...
        (-1:1)*dx, (-1:1)*dx), 'beamformingCpp:invalidArray');

    fprintf('Beamforming MEX path checks passed.\n');
end


function stats = compareCase(name, noBeam, unitBeam)
    assert(isequal(size(noBeam), size(unitBeam)), '%s size changed.', name);
    assert(all(isfinite(real(noBeam(:)))) && all(isfinite(imag(noBeam(:)))) && ...
           all(isfinite(real(unitBeam(:)))) && all(isfinite(imag(unitBeam(:)))), ...
        '%s produced non-finite values.', name);

    delta = unitBeam - noBeam;
    stats.maxAbs = max(abs(delta(:)));
    stats.scale = max(abs(noBeam(:)));
    tolerance = 5e-6 * stats.scale + 1e-6;

    fprintf('%-24s max |unit beam - no beam| = %.6g\n', name, stats.maxAbs);
    assert(stats.maxAbs <= tolerance, ...
        '%s unit-beam result differs from no-beam result.', name);
end


function assertCoreError(functionHandle, expectedIdentifier)
    try
        functionHandle();
        error('harbut:test:missingError', ...
            'Expected %s was not raised.', expectedIdentifier);
    catch errorInfo
        assert(strcmp(errorInfo.identifier, expectedIdentifier), ...
            'Expected %s, received %s.', ...
            expectedIdentifier, errorInfo.identifier);
    end
end
