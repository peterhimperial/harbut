function stats = diagnoseRegularisationGradients
%DIAGNOSEREGULARISATIONGRADIENTS Check regularisation gradients numerically.
%
% This is a diagnostic for the historical TFT regularisation routines. It
% compares the returned gradients with centred finite-difference directional
% derivatives of the corresponding cost functions. No implementation is
% changed by this test.

    rng(1234, 'twister');

    nx = 7;
    ny = 8;
    dx = 0.3;

    field = 1 + 0.1 * randn(nx, ny);
    direction = randn(nx, ny);

    interiorDirection = zeros(nx, ny);
    interiorDirection(2:end-1, 2:end-1) = ...
        randn(nx - 2, ny - 2);

    step = 1e-7;

    stats.first = checkGradient(@(f) harbut.internal.getGrad1st(f, dx), ...
        field, direction, interiorDirection, step);
    stats.second = checkGradient(@(f) harbut.internal.getGrad2nd(f, dx), ...
        field, direction, interiorDirection, step);
    stats.tv = checkGradient(@harbut.internal.getGradTotVar, ...
        field, direction, interiorDirection, step);

    % Check the mixed second derivative independently on f(x,y) = x*y,
    % for which d2f/dxdy = 1 everywhere away from the boundary.
    x = (0:nx-1) * dx;
    y = (0:ny-1) * dx;
    [X, Y] = ndgrid(x, y);
    [~, ~, d2fdxdy] = harbut.internal.derivativeCalcs2nd(X .* Y, dx);
    mixedInterior = d2fdxdy(2:end-1, 2:end-1);
    stats.mixedDerivativeMean = mean(mixedInterior(:));
    stats.mixedDerivativeMaxError = max(abs(mixedInterior(:) - 1));

    fprintf('Regularisation gradient diagnostics\n');
    printResult('First derivative, full field', stats.first.full);
    printResult('First derivative, interior', stats.first.interior);
    printResult('Second derivative, full field', stats.second.full);
    printResult('Second derivative, interior', stats.second.interior);
    printResult('Total variation, full field', stats.tv.full);
    printResult('Total variation, interior', stats.tv.interior);
    fprintf('Mixed derivative f=x*y: mean = %.12g, max |error from 1| = %.3g\n', ...
        stats.mixedDerivativeMean, stats.mixedDerivativeMaxError);

    maxGradientError = max([stats.first.full.relativeError, ...
        stats.first.interior.relativeError, ...
        stats.second.full.relativeError, ...
        stats.second.interior.relativeError, ...
        stats.tv.full.relativeError, ...
        stats.tv.interior.relativeError]);

    assert(maxGradientError < 1e-6, ...
        'One or more regularisation gradients failed the finite-difference check.');
    assert(stats.mixedDerivativeMaxError < 1e-10, ...
        'Mixed second-derivative stencil failed the analytic f=x*y check.');

    fprintf('Regularisation gradient checks passed.\n');
end

function result = checkGradient(fun, field, direction, interiorDirection, step)
    [~, gradient] = fun(field);

    result.full = directionalCheck(fun, field, gradient, direction, step);
    result.interior = directionalCheck(fun, field, gradient, ...
        interiorDirection, step);
end

function result = directionalCheck(fun, field, gradient, direction, step)
    [costPlus, ~] = fun(field + step * direction);
    [costMinus, ~] = fun(field - step * direction);

    result.finiteDifference = (costPlus - costMinus) / (2 * step);
    result.gradientDotDirection = sum(gradient(:) .* direction(:));
    result.relativeError = abs(result.finiteDifference - ...
        result.gradientDotDirection) / max([1, abs(result.finiteDifference), ...
        abs(result.gradientDotDirection)]);
end

function printResult(label, result)
    fprintf('%-34s FD = % .8e, grad.d = % .8e, rel err = %.3g\n', ...
        label, result.finiteDifference, result.gradientDotDirection, ...
        result.relativeError);
end
