function stats = compareRegressionReference(referenceFile)
%COMPAREREGRESSIONREFERENCE Compare current output with the frozen baseline.
%
% stats = compareRegressionReference
% stats = compareRegressionReference(referenceFile)

    thisDir = fileparts(mfilename('fullpath'));
    if nargin < 1
        referenceFile = fullfile(thisDir, 'harbut_regression_reference.mat');
    end

    reference = load(referenceFile, 'inputs', 'outputs');
    current = harbutRegressionCases(reference.inputs);

    stats.tft = compareReal('TFT velocity', current.tft, reference.outputs.tft, ...
                            1e-8, 1e-5);
    stats.tftInputTimes = compareRealWithNaNs('TFT input times', current.tftInputTimes, ...
                                              reference.outputs.tftInputTimes, 1e-12, 1e-14);
    stats.beamformingHomogeneous = compareComplex('Beamforming homogeneous', ...
        current.beamformingHomogeneous, reference.outputs.beamformingHomogeneous, ...
        2e-6, 1e-9);
    stats.beamformingBackground = compareComplex('Beamforming background', ...
        current.beamformingBackground, reference.outputs.beamformingBackground, ...
        2e-6, 1e-9);
    stats.beamformingOverlapHomogeneous = compareComplex( ...
        'Beamforming overlap homogeneous', ...
        current.beamformingOverlapHomogeneous, ...
        reference.outputs.beamformingOverlapHomogeneous, 2e-6, 1e-9);
    stats.beamformingOverlapBackground = compareComplex( ...
        'Beamforming overlap background', ...
        current.beamformingOverlapBackground, ...
        reference.outputs.beamformingOverlapBackground, 2e-6, 1e-9);
    stats.dtHomogeneousVelocity = compareReal('BF-to-DT homogeneous velocity', ...
        current.dtHomogeneousVelocity, reference.outputs.dtHomogeneousVelocity, ...
        2e-6, 1e-5);
    stats.dtHomogeneousObject = compareComplex('BF-to-DT homogeneous object', ...
        current.dtHomogeneousObject, reference.outputs.dtHomogeneousObject, ...
        2e-6, 1e-9);
    stats.dtBackgroundVelocity = compareReal('BF-to-DT background velocity', ...
        current.dtBackgroundVelocity, reference.outputs.dtBackgroundVelocity, ...
        2e-6, 1e-5);
    stats.dtBackgroundObject = compareComplex('BF-to-DT background object', ...
        current.dtBackgroundObject, reference.outputs.dtBackgroundObject, ...
        2e-6, 1e-9);

    stats.regularisation.firstCost = compareScalar('First-derivative cost', ...
        current.regularisation.firstCost, reference.outputs.regularisation.firstCost, 1e-12, 1e-20);
    stats.regularisation.firstGradient = compareReal('First-derivative gradient', ...
        current.regularisation.firstGradient, reference.outputs.regularisation.firstGradient, 1e-12, 1e-12);
    stats.regularisation.secondCost = compareScalar('Second-derivative cost', ...
        current.regularisation.secondCost, reference.outputs.regularisation.secondCost, 1e-12, 1e-20);
    stats.regularisation.secondGradient = compareReal('Second-derivative gradient', ...
        current.regularisation.secondGradient, reference.outputs.regularisation.secondGradient, 1e-12, 1e-6);
    stats.regularisation.tvCost = compareScalar('TV cost', ...
        current.regularisation.tvCost, reference.outputs.regularisation.tvCost, 1e-12, 1e-20);
    stats.regularisation.tvGradient = compareReal('TV gradient', ...
        current.regularisation.tvGradient, reference.outputs.regularisation.tvGradient, 1e-12, 1e-8);

    fprintf('HARBUT regression comparison passed.\n');
end


function stats = compareReal(name, actual, expected, relTol, absTol)
    assert(isequal(size(actual), size(expected)), '%s size changed.', name);
    assert(all(isfinite(actual(:))) && all(isfinite(expected(:))), ...
        '%s contains non-finite values.', name);

    delta = actual - expected;
    stats.maxAbs = max(abs(delta(:)));
    stats.rms = sqrt(mean(abs(delta(:)).^2));
    stats.scale = max(abs(expected(:)));
    tolerance = absTol + relTol * stats.scale;

    fprintf('%-28s max |difference| = %.6g\n', name, stats.maxAbs);
    assert(stats.maxAbs <= tolerance, ...
        '%s changed: max difference %.6g exceeds tolerance %.6g.', ...
        name, stats.maxAbs, tolerance);
end


function stats = compareRealWithNaNs(name, actual, expected, relTol, absTol)
    assert(isequal(size(actual), size(expected)), '%s size changed.', name);

    actualNaN = isnan(actual);
    expectedNaN = isnan(expected);
    assert(isequal(actualNaN, expectedNaN), '%s NaN mask changed.', name);

    finiteMask = ~expectedNaN;
    assert(all(isfinite(actual(finiteMask))) && all(isfinite(expected(finiteMask))), ...
        '%s contains non-finite values other than the expected NaNs.', name);

    delta = actual(finiteMask) - expected(finiteMask);
    if isempty(delta)
        stats.maxAbs = 0;
        stats.rms = 0;
        stats.scale = 0;
    else
        stats.maxAbs = max(abs(delta));
        stats.rms = sqrt(mean(abs(delta).^2));
        stats.scale = max(abs(expected(finiteMask)));
    end
    tolerance = absTol + relTol * stats.scale;

    fprintf('%-28s max |difference| = %.6g\n', name, stats.maxAbs);
    assert(stats.maxAbs <= tolerance, ...
        '%s changed: max difference %.6g exceeds tolerance %.6g.', ...
        name, stats.maxAbs, tolerance);
end


function stats = compareComplex(name, actual, expected, relTol, absTol)
    assert(isequal(size(actual), size(expected)), '%s size changed.', name);
    assert(all(isfinite(real(actual(:)))) && all(isfinite(imag(actual(:)))) && ...
           all(isfinite(real(expected(:)))) && all(isfinite(imag(expected(:)))), ...
        '%s contains non-finite values.', name);

    delta = actual - expected;
    stats.maxAbs = max(abs(delta(:)));
    stats.rms = sqrt(mean(abs(delta(:)).^2));
    stats.scale = max(abs(expected(:)));
    tolerance = absTol + relTol * stats.scale;

    fprintf('%-28s max |difference| = %.6g\n', name, stats.maxAbs);
    assert(stats.maxAbs <= tolerance, ...
        '%s changed: max difference %.6g exceeds tolerance %.6g.', ...
        name, stats.maxAbs, tolerance);
end


function stats = compareScalar(name, actual, expected, relTol, absTol)
    stats.maxAbs = abs(actual - expected);
    stats.rms = stats.maxAbs;
    stats.scale = abs(expected);
    tolerance = absTol + relTol * stats.scale;

    fprintf('%-28s |difference|     = %.6g\n', name, stats.maxAbs);
    assert(isfinite(actual) && isfinite(expected) && stats.maxAbs <= tolerance, ...
        '%s changed: difference %.6g exceeds tolerance %.6g.', ...
        name, stats.maxAbs, tolerance);
end
