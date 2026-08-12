function [ kMat ] = genIncKMat( sx, sy, rx, ry, c0, freq, bgC, gx, gy )
%incField - generates incident field
%
%   [ kMat ] = incField( sx, sy, rx, ry, c0, freq, bgC, gx, gy )
%
%sx, sy - source locations (1D arrays) (m)
%rx, ry - receiver locations (1D arrays) (m)
%c0 - background sound speed (m/s)
%freq - frequency to use (Hz)
%bgC - (optional) background velocity field
%gx, gy - (optional) 1D arrays of the grid lines defining bgC
%kMat - calculated scattering matrix. Source is taken to be a perfect
%           Green's function.
%
% Written by P. Huthwaite, Nov 2011
    sx = sx(:).';
    sy = sy(:).';
    rx = rx(:);
    ry = ry(:);
    
    nSrc = length(sx);
    nRec = length(rx);
    
    k0 = 2*pi*freq/c0;

    [RX, SX] = meshgrid(rx,sx);
    [RY, SY] = meshgrid(ry,sy);
    
    dist = sqrt((RX-SX).^2+(RY-SY).^2);
    
    kMat0 = -1i/4*besselh(0,1,k0*dist);
    
    if nargin == 6 
        kMat = kMat0;
    elseif nargin == 9
        requireEikonalSolver(false);

        dpx = gx(2)-gx(1);
        cpx = mean(gx);
        cpy = mean(gy);
        centre = [cpx cpy];
        sources = [sx(:) sy(:)];
        
        dist = eikonalField(1./bgC,dpx,centre,sources) - ...
               eikonalField(1./c0*ones(size(bgC)),dpx,centre,sources);
        
        %interpolate
        tArr = zeros(nRec,nSrc);
        for sCnt = 1:nSrc
            tArr(:,sCnt) = interp2(gx,gy,squeeze(dist(:,:,sCnt)).',rx,ry);
        end
       
        omega = 2*pi*freq;
        
        kMat = kMat0 .* exp(1i*omega*tArr);
    end
    
end