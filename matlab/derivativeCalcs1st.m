function [ dfdx, dfdy ] = derivativeCalcs1st( field, dx )
%derivativeCalcs1st - calculate 1st order spatial derivatives from a given field. Used in imaging regularisation.
%
%[ dfdx, dfdy ] = derivativeCalcs1st( field, dx )
%
%field - the field to differentiate
%dx - grid spacing
%dfdx, dfdy - first order derivatives df/dx and df/dy
%
% Written by P. Huthwaite, September 2011
    [npx, npy] = size(field);
    dfdx = zeros(npx, npy);
    dfdy = zeros(npx, npy);
           
    dfdx(1:npx-1,:) = 1/dx*(field(2:npx,:)-field(1:npx-1,:));
    dfdy(:,1:npy-1) = 1/dx*(field(:,2:npy)-field(:,1:npy-1));
    
end
