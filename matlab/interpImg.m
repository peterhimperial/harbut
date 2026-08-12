function [ newImg ] = interpImg( img, gx, gy, gnx, gny, bgVal )
%interpImg - interpolates an image using cartesian ordering
%
%   [ newImg ] = interpImg( img, gx, gy, gnx, gny, bgVal )
%
%img - the image to be interpolated
%gx, gy - grid lines for the image to be interpolated
%gnx, gny - grid lines for the new image
%bgVal - (optional) value to set to outside the grid
%newImg - the output, new image
%
% Written by P. Huthwaite, Jan 2012
    [GNX, GNY] = ndgrid(gnx,gny);
    if nargin > 5
        newImg = interp2(gy, gx, img, GNY,GNX,'*linear',bgVal);
    else
        newImg = interp2(gy, gx, img, GNY,GNX,'*linear');
    end
end

