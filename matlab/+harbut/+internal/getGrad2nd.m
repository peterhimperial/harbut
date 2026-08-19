function [costFn, grad] = getGrad2nd(field, dx)
%GETGRAD2ND Second-derivative quadratic regularisation and gradient.
%
% [costFn, grad] = getGrad2nd(field, dx)
%
% The penalty is the sum of squared d2f/dx2, d2f/dy2 and d2f/(dx dy)
% values over the interior of the grid. The returned gradient is the exact
% discrete gradient of that same penalty, including its boundary-node
% contributions.
%
% Written by P. Huthwaite, September 2011
% Gradient and mixed-derivative handling corrected August 2026.

    [d2fdx2, d2fdy2, d2fdxdy] = harbut.internal.derivativeCalcs2nd(field, dx);

    qxx = zeros(size(field));
    qyy = zeros(size(field));
    qxy = zeros(size(field));

    qxx(2:end-1, 2:end-1) = d2fdx2(2:end-1, 2:end-1);
    qyy(2:end-1, 2:end-1) = d2fdy2(2:end-1, 2:end-1);
    qxy(2:end-1, 2:end-1) = d2fdxdy(2:end-1, 2:end-1);

    costFn = sum(qxx(:).^2 + qyy(:).^2 + qxy(:).^2);

    grad = zeros(size(field));
    dx2 = dx^2;

    % Adjoint of the centred d2/dx2 operator.
    q = qxx(2:end-1, :);
    grad(1:end-2, :) = grad(1:end-2, :) + 2 * q / dx2;
    grad(2:end-1, :) = grad(2:end-1, :) - 4 * q / dx2;
    grad(3:end, :) = grad(3:end, :) + 2 * q / dx2;

    % Adjoint of the centred d2/dy2 operator.
    q = qyy(:, 2:end-1);
    grad(:, 1:end-2) = grad(:, 1:end-2) + 2 * q / dx2;
    grad(:, 2:end-1) = grad(:, 2:end-1) - 4 * q / dx2;
    grad(:, 3:end) = grad(:, 3:end) + 2 * q / dx2;

    % Adjoint of the centred mixed-derivative operator. The factor of two
    % from differentiating q.^2 changes 1/(4*dx^2) to 1/(2*dx^2).
    q = qxy(2:end-1, 2:end-1) / (2 * dx2);
    grad(3:end, 3:end) = grad(3:end, 3:end) + q;
    grad(3:end, 1:end-2) = grad(3:end, 1:end-2) - q;
    grad(1:end-2, 3:end) = grad(1:end-2, 3:end) - q;
    grad(1:end-2, 1:end-2) = grad(1:end-2, 1:end-2) + q;
end
