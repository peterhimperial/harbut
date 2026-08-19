function [costFn, grad] = getGrad1st(field, dx)
%GETGRAD1ST First-derivative quadratic regularisation and gradient.
%
% [costFn, grad] = getGrad1st(field, dx)
%
% The field uses x as its first dimension and y as its second. Forward
% differences are used wherever the neighbouring node exists.
%
% Written by P. Huthwaite, September 2011
% Boundary-gradient handling corrected August 2026.

    [dfdx, dfdy] = harbut.internal.derivativeCalcs1st(field, dx);

    xDiff = dfdx(1:end-1, :);
    yDiff = dfdy(:, 1:end-1);

    costFn = sum(xDiff(:).^2) + sum(yDiff(:).^2);

    grad = zeros(size(field));

    % Adjoint of the forward x-difference operator.
    grad(1:end-1, :) = grad(1:end-1, :) - 2 * xDiff / dx;
    grad(2:end, :) = grad(2:end, :) + 2 * xDiff / dx;

    % Adjoint of the forward y-difference operator.
    grad(:, 1:end-1) = grad(:, 1:end-1) - 2 * yDiff / dx;
    grad(:, 2:end) = grad(:, 2:end) + 2 * yDiff / dx;
end
