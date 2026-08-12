function [ dtVel, dtImg ] = bfToDt( bfImg, gx, gy, c0, freq, kLims, bgC, bgGx,bgGy )
%bfToDt - converts the beamforming image to diffraction tomography via a filter
%
%   [ dtVel, dtImg ] = bfToDt( bfImg, gx, gy, c0, freq, kLims, bgC, bgGx,bgGy )
%
%dtVel - velocity image
%dtImg - DT object function O_delta
%conv - convergence parameter
%bfImg - the BF image which we filter
%gx, gy - grid line locations (evenly spaced)
%c0 - background sound speed
%freq - frequency
%kLims - vector of limits of low pass filter; first term is where it starts 
%        tapering, second is where it ends (eg [0.9 1.0]*0.8)
%bgC, bgGx, bgGy - optional background image and grid lines (if used BG in BF)
%
% Written by P. Huthwaite June 2011
% Updated Feb 2012 (PH) - name changed since does not depend on circular array

    bfImg(~isfinite(bfImg)) = 0;


    nkx = length(gx);
    nky = length(gy);
    dpx = gx(2) - gx(1);
    dkx = 1./(dpx*nkx)*2*pi;
    dky = 1./(dpx*nky)*2*pi;

    hnkx = round(nkx/2);
    hnky = round(nky/2);
    
    kx = (0:nkx-1)*dkx;
    ky = (0:nky-1)*dky;

    kx(nkx:-1:hnkx+1) = -(1:(nkx-hnkx))*dkx;
    ky(nky:-1:hnky+1) = -(1:(nky-hnky))*dky;
    
       
    k0 = 2*pi*freq/c0;
    
    [KX, KY] = ndgrid(kx, ky);    
    KR = sqrt(KX.^2+KY.^2);
    KRs = KR;
    if length(kLims) == 2
        KRFilt = 0.5*(1+cos(pi*( KRs/k0-kLims(1) )/( kLims(2)-kLims(1) )));
        KRFilt(KRs/k0 < kLims(1)) = 1;
        KRFilt(KRs/k0 >= kLims(2)) = 0;
    elseif length(kLims) == 4
        KRFilt = 0.5*(1+cos(pi*( KRs/k0-kLims(3) )/( kLims(4)-kLims(3) )));
        KRFilt(KRs/k0 < kLims(3)) = 1;
        KRFilt(KRs/k0 >= kLims(4)) = 0;
        
        KRFilt2 = 0.5*(1-cos(pi*( KRs/k0-kLims(1) )/( kLims(2)-kLims(1) )));
        KRFilt2(KRs/k0 < kLims(1)) = 0;
        KRFilt2(KRs/k0 >= kLims(2)) = 1;
        
        KRFilt = KRFilt.*KRFilt2;
        
%         figure
%         cartimagesc(KRFilt)
    end
    

    %bigPi = exp(1i*pi/4)/sqrt(8*pi*k0);
    
    filt=-k0*KR.*sqrt(1-(KR/2/k0).^2)/(8*pi^2);% / bigPi;  
    filtS = filt;
    %filtS = fftshift(filt);
    filtS(~isfinite(filtS)) = 0;
    
    dkr = sqrt(dkx^2+dky^2);
    pixfact = 0.2; %do this as an input
    kr1 = dkr*pixfact;
    filtS(1,1) = -k0*kr1.*sqrt(1-(kr1/2/k0).^2)/(8*pi^2)*1;
%     figure
%     cartimagesc(fftshift(KRFilt))
    
    %now apply that mutha
    bfImgF = fft2(bfImg);
    
    bfImgFilt = bfImgF.*filtS.*KRFilt;
    
    
    
%     centVal = mean(abs([bfImgFilt(2,1) bfImgFilt(2,2) bfImgFilt(1,2) bfImgFilt(1,end) ...
%         bfImgFilt(2,end) bfImgFilt(end,end) bfImgFilt(end,2) bfImgFilt(end,1)]))
%     bfImgFilt(1,1) = centVal;

%     disp(bfImgF(1,1))
%     
%     figure
% %     %cartimagesc(fftshift(abs(filt.*KRFilt)))
%      cartimagesc(fftshift(abs(bfImgF)))
%  %     axis image
%      colorbar

    
    bfImgFilt(~isfinite(bfImgFilt)) = 0;
    
    
    dtImg = ifft2(bfImgFilt);
%    dtImg = dtImg.*-1/(2*pi).^2;
    
    if nargin == 9
        [GX, GY] = ndgrid(gx,gy);
%         disp(length(bgGy))
%         disp(length(bgGx))
%         disp(size(bgC))
        bgResamp = interp2(bgGy, bgGx, bgC,GY,GX,'*linear',c0);
        OBG = k0.^2*((c0./bgResamp).^2 - 1);
    else
        OBG = 0;
    end
    
%     size(dtImg)
%     size(OBG)

    dtVel = c0./real(sqrt(real(dtImg+OBG)./k0^2+1));
end

