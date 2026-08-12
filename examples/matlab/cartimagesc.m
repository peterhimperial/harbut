function [  ] = cartimagesc( v1, v2, v3, v4 )
%function [  ] = cartimagesc( imData, gx, gy, clim )
%cartimagesc - equivalent of matlab's imagesc for cartesian ordered images
%
%cartimagesc( gx, gy, imData, clim )
%
%Images are generally stored and loaded into matlab with x as the first 
%dimension and y as the second dimension. Both coordinates are stored low 
%to high, with standard cartesian coordinates, so the first row of the 
%image is at the lowest position. These two aspects will result in the 
%image, if plotted as a matrix by matlab, being transposed and flipped - 
%forming a rotation. This function plots the image as it should be.
%
%gx, gy - (optional) each is a 1D array containing the locations of the pixels
%imData - the 2D array of data you want to plot
%clim - (optional) is an array of the two colour limits for the image
%
% Written by P. Huthwaite, March 2011
% Updated March 2013 to deal with 3D data (i.e. 'full colour' images)
% Updated Dec 2015 to cope with more logical order
% Updated Jan 2016 to take absolute if complex numbers

    if nargin == 1
        imData = v1;
    elseif nargin == 3
        imData = v3;
        gx = v1;
        gy = v2;
    elseif nargin == 4
        imData = v3;
        gx = v1;
        gy = v2;
        clim = v4;
    else
        error('Incorrect number of arguments: %d',nargin)
    end
    
    if nargin == 1
        nx = size(imData,1);
        gx = 1:nx;
        
        ny = size(imData,2);
        gy = 1:ny;
    else
        nx = length(gx);
        ny = length(gy);
    end
    
    if ~isreal(imData)
        warning('Imaginary component present, taking absolute')
        imData = abs(imData);
    end
    
    if ismatrix(imData)
        imPlot = imData.';
    elseif ndims(imData) == 3
        imPlot = permute(imData,[2,1,3]);
    end
    imagesc(gx, gy, imPlot)
    axis xy
    if nargin >= 4
        caxis(clim);
    end
    axis image
    colorbar
end

