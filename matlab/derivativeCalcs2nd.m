function [ d2fdx2, d2fdy2, d2fdxdy ] = derivativeCalcs2nd( field, dx )
%derivativeCalcs2nd - calculate 2nd order spatial derivatives from a given field. Used in imaging regularisation.
%
%[ d2fdx2, d2fdy2, d2fdxdy ] = derivativeCalcs2nd( field, dx )
%
%field - the field to differentiate
%dx - grid spacing
%d2fdx2, d2fdy2, d2fdxdy - second order derivatives d_2 f/dx^2, d_2 f/dy^2 and d_2 f/dxdy
%
% Written by P. Huthwaite, September 2011
    [npx, npy] = size(field);
    d2fdx2 = zeros(npx, npy);
    d2fdy2 = zeros(npx, npy);
    d2fdxdy = zeros(npx, npy);
       
    d2fdx2(2:npx-1,:) = (field(1:npx-2,:) + -2*field(2:npx-1,:) + field(3:npx,:))*1/(dx.^2);
    d2fdy2(:,2:npy-1) = (field(:,1:npy-2) + -2*field(:,2:npy-1) + field(:,3:npy))*1/(dx.^2);
    
    d2fdxdy(2:npx-1,2:npy-1) = 2/4*1/(dx.^2)*(-field(1:npx-2,1:npy-2) + -field(3:npx,3:npy) + field(1:npx-2,3:npy) + field(3:npx,1:npy-2) );
end
