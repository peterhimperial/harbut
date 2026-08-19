function stats = diagnoseBfToDt()
%DIAGNOSEBFTODT Check analytic properties of the BF-to-DT filtering stage.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));

    c0 = 1500;
    freq = 150e3;
    dx = 1.0e-3;
    gx = (-10:10) * dx;
    gy = (-8:8) * dx;
    [X, Y] = ndgrid(gx, gy);

    kLowPass = [0.9 1.0];
    kBandPass = [0.25 0.35 1.65 1.85];

    field1 = 2e-4 * exp(-((X + 2e-3).^2 + (Y - 1e-3).^2) / (5e-3)^2) ...
        .* exp(1i * (130*X - 90*Y));
    field2 = 1.5e-4 * exp(-((X - 3e-3).^2 + (Y + 2e-3).^2) / (6e-3)^2) ...
        .* exp(1i * (-70*X + 110*Y + 0.3));

    fprintf('BF-to-DT diagnostics\n');

    %% Homogeneous zero-field identity.
    [velocityZero, objectZero] = harbut.bfToDt(zeros(size(X)), gx, gy, ...
        c0, freq, kLowPass);
    stats.zeroObjectMax = max(abs(objectZero(:)));
    stats.zeroVelocityMax = max(abs(velocityZero(:) - c0));
    fprintf('Zero field: object max = %.3g, velocity error = %.3g\n', ...
        stats.zeroObjectMax, stats.zeroVelocityMax);
    assert(stats.zeroObjectMax < 1e-14 && stats.zeroVelocityMax < 1e-10, ...
        'Zero beamformed field did not reproduce the homogeneous background.');

    %% The object-function filter is linear.
    [~, object1] = harbut.bfToDt(field1, gx, gy, c0, freq, kBandPass);
    [~, object2] = harbut.bfToDt(field2, gx, gy, c0, freq, kBandPass);
    [~, objectSum] = harbut.bfToDt(field1 + field2, gx, gy, c0, freq, kBandPass);
    linearityScale = max([max(abs(objectSum(:))), 1]);
    stats.linearityError = max(abs(objectSum(:) - object1(:) - object2(:))) ...
        / linearityScale;
    fprintf('Object-filter linearity relative error = %.3g\n', stats.linearityError);
    assert(stats.linearityError < 1e-12, ...
        'BF-to-DT object filtering is not numerically linear.');

    %% Preserve the historical nonzero DC replacement for a low-pass filter.
    constantAmplitude = 2.3e-4;
    [~, constantObject] = harbut.bfToDt(constantAmplitude * ones(size(X)), ...
        gx, gy, c0, freq, kLowPass);
    k0 = 2*pi*freq/c0;
    dkx = 2*pi / (dx * numel(gx));
    dky = 2*pi / (dx * numel(gy));
    kr1 = 0.2 * sqrt(dkx^2 + dky^2);
    expectedDc = constantAmplitude * ...
        (-k0 * kr1 * sqrt(1 - (kr1/(2*k0))^2) / (8*pi^2));
    stats.dcReplacementError = max(abs(constantObject(:) - expectedDc));
    fprintf('Low-pass DC replacement max error = %.3g\n', stats.dcReplacementError);
    assert(stats.dcReplacementError < 1e-12 * max(1, abs(expectedDc)), ...
        'Historical BF-to-DT DC replacement changed.');

    %% A four-limit band-pass suppresses DC completely.
    [~, bandPassConstant] = harbut.bfToDt(constantAmplitude * ones(size(X)), ...
        gx, gy, c0, freq, kBandPass);
    stats.bandPassDcMax = max(abs(bandPassConstant(:)));
    fprintf('Band-pass constant-field object max = %.3g\n', stats.bandPassDcMax);
    assert(stats.bandPassDcMax < 1e-14, ...
        'Band-pass filter did not suppress the constant spatial component.');

    %% With no scattered field, the supplied background must be recovered.
    background = c0 + 35 * exp(-((X - 1e-3).^2 + (Y + 2e-3).^2) / (6e-3)^2);
    [velocityBackground, objectBackground] = harbut.bfToDt(zeros(size(X)), ...
        gx, gy, c0, freq, kBandPass, background, gx, gy);
    stats.backgroundObjectMax = max(abs(objectBackground(:)));
    stats.backgroundVelocityError = max(abs(velocityBackground(:) - background(:)));
    fprintf('Background identity: object max = %.3g, velocity error = %.3g\n', ...
        stats.backgroundObjectMax, stats.backgroundVelocityError);
    assert(stats.backgroundObjectMax < 1e-14 && stats.backgroundVelocityError < 1e-9, ...
        'Zero scattered field did not reproduce the supplied background.');

    %% Explicitly reject a grid geometry that the historical filter cannot use.
    badGy = gy * 1.1;
    stats.invalidGridRejected = false;
    try
        harbut.bfToDt(zeros(size(X)), gx, badGy, c0, freq, kLowPass);
    catch errorInfo
        stats.invalidGridRejected = strcmp(errorInfo.identifier, ...
            'harbut:bfToDt:gridSpacing');
    end
    assert(stats.invalidGridRejected, ...
        'bfToDt did not reject mismatched x/y grid spacing.');

    fprintf('BF-to-DT checks passed.\n');
end
