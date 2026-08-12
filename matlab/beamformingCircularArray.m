function [ img ] = beamformingCircularArray( kMat, freq, c0, tx, ty, gx, gy, bgC, bgGx, bgGy )
%beamformingCircularArray - perform beamforming for the circular array
%   
%   [ img ] = beamformingCircularArray( kMat, freq, c0, tx, ty, gx, gy, bgC, bgGx, bgGy )
%
%img - the BF image
%kMat - the k matrix. First dim receiver, second source.
%freq - frequency
%c0 - background sound speed
%tx, ty - vectors of transducer x and y coords
%gx, gy - grid line locations (evenly spaced)
%bgC, bgGx, bgGy - optional background image and grid lines
%
%Function requires eikonalField() if using a background
%
% Written by P. Huthwaite June 2011

    kMat(~isfinite(kMat)) = 0;

    tx = tx(:);
    ty = ty(:);
    k0 = 2*pi*freq/c0;
    bigPi = exp(1i*pi/4)/sqrt(8*pi*k0);

    kMat = kMat./(bigPi.^2);
    %kMat = kMat./(-bigPi);

    img = zeros(length(gx), length(gy));
    
    nArray = length(tx);

    %angMax = 70/360*2*pi;
    %angSlope = 25 / 360 * 2*pi;
    
    if nargin == 7
        %no background
        hwt = waitbar(0,'Performing BF algorithm...');
        for xp=1:length(gx)
            waitbar(xp/length(gx))
            xl = gx(xp);
            xsqS = (xl-tx).^2;

            for yp=1:length(gy)
                yl = gy(yp);

                rs = sqrt(xsqS + (yl-ty).^2);

                gzInc = sqrt(rs).*(exp(-1i*k0*rs));

                img(xp,yp) = gzInc.' * (kMat * gzInc);
            end
        end
        close(hwt)
    elseif nargin == 10
        requireEikonalSolver(false);
   
        %interpolate background
        [GX, GY] = ndgrid(gx,gy);
        bgResamp = interp2(bgGy, bgGx, bgC,GY,GX,'*linear',c0);

        %generate distortion fields
        dpx = gx(2)-gx(1);
        cpx = mean(gx);
        cpy = mean(gy);
        omega = 2*pi*freq;
        centre = [cpx cpy];
        sources = [tx(:) ty(:)];
        distS = eikonalField(1./bgResamp,dpx,centre,sources) - ...
                eikonalField(1./c0*ones(size(bgResamp)),dpx,centre,sources);
        pS = exp(-1i*omega*distS);
        clear distS


        hwt = waitbar(0,'Performing BF algorithm...');
        for xp=1:length(gx)
            waitbar(xp/length(gx))
            xl = gx(xp);
            xsqS = (xl-tx).^2;

            for yp=1:length(gy)
                yl = gy(yp);

                rs = sqrt(xsqS + (yl-ty).^2);

                gzInc = sqrt(rs).*exp(-1i*k0*rs).*squeeze(pS(xp,yp,:));

                img(xp,yp) = gzInc.' * (kMat * gzInc);
            end
        end
        close(hwt)
    else
        disp('Incorrect number of arguments.')
    end
    
    img=img/(nArray*nArray)*4*pi^2;

end

