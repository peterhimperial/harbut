function [ dist ] = genDist( sx, sy, rx, ry )
%incField - generates matrix of distances for an array
%
%   [ dist ] = genDist( sx, sy, rx, ry )
%
%sx, sy - source locations (1D arrays) (m)
%rx, ry - receiver locations (1D arrays) (m) [optional]
%dist - calculated distance.
%
% Written by P. Huthwaite, Sept 2016
    sx = sx(:).';
    sy = sy(:).';
    if nargin < 3
        rx = sx(:);
        ry = sy(:);
    else
        rx = rx(:);
        ry = ry(:);
    end
    
    nSrc = length(sx);
    nRec = length(rx);
    
    [RX, SX] = meshgrid(rx,sx);
    [RY, SY] = meshgrid(ry,sy);
    
    dist = sqrt((RX-SX).^2+(RY-SY).^2);
   
end