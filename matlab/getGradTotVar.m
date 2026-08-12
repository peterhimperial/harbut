function [costFn, grad] = getGradTotVar(field)
%GETGRADTOTVAR Total-variation regularisation and gradient.
%
% [costFn, grad] = getGradTotVar(field)
%
% This preserves the historical one-sided TV definition: each node from
% (2,2) onwards is compared with its neighbour in -x and -y. The returned
% gradient is the exact discrete gradient of that cost, including boundary
% contributions.
%
% Written by P. Huthwaite, September 2011
% Boundary-gradient handling corrected August 2026.

    dxBack = field(2:end, 2:end) - field(1:end-1, 2:end);
    dyBack = field(2:end, 2:end) - field(2:end, 1:end-1);

    magnitude = sqrt(dxBack.^2 + dyBack.^2);
    costFn = sum(magnitude(:));

    xWeight = zeros(size(magnitude));
    yWeight = zeros(size(magnitude));
    nonzero = magnitude > 0;

    xWeight(nonzero) = dxBack(nonzero) ./ magnitude(nonzero);
    yWeight(nonzero) = dyBack(nonzero) ./ magnitude(nonzero);

    grad = zeros(size(field));

    grad(2:end, 2:end) = grad(2:end, 2:end) + xWeight + yWeight;
    grad(1:end-1, 2:end) = grad(1:end-1, 2:end) - xWeight;
    grad(2:end, 1:end-1) = grad(2:end, 1:end-1) - yWeight;
end
