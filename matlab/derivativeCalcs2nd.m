function [d2fdx2, d2fdy2, d2fdxdy] = derivativeCalcs2nd(field, dx)
%DERIVATIVECALCS2ND Calculate second spatial derivatives of a field.
%
% [d2fdx2, d2fdy2, d2fdxdy] = derivativeCalcs2nd(field, dx)
%
% The field uses x as its first dimension and y as its second. Centred
% differences are used on interior nodes; derivative values are zero where
% the corresponding centred stencil does not fit inside the grid.
%
% Written by P. Huthwaite, September 2011
% Mixed-derivative stencil corrected August 2026.

    [npx, npy] = size(field);

    d2fdx2 = zeros(npx, npy);
    d2fdy2 = zeros(npx, npy);
    d2fdxdy = zeros(npx, npy);

    dx2 = dx^2;

    d2fdx2(2:end-1, :) = ...
        (field(1:end-2, :) - 2 * field(2:end-1, :) + field(3:end, :)) / dx2;

    d2fdy2(:, 2:end-1) = ...
        (field(:, 1:end-2) - 2 * field(:, 2:end-1) + field(:, 3:end)) / dx2;

    % Standard centred mixed derivative d2f/(dx dy).
    d2fdxdy(2:end-1, 2:end-1) = (...
          field(3:end, 3:end) ...
        - field(3:end, 1:end-2) ...
        - field(1:end-2, 3:end) ...
        + field(1:end-2, 1:end-2)) / (4 * dx2);
end
