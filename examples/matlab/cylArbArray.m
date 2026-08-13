function [ kMatScat ] = cylArbArray( c0, cCyl, rho0, rhoCyl, attenCyl, radCyl, xCyl, yCyl, freq, sx, sy, rx, ry, truncateRatio)
%cylArbArray - analytically calculates the field scattered by a cylinder
%
%   [ kMatScat ] = cylArbArray( c0, cCyl, rho0, rhoCyl, attenCyl, radCyl, xCyl, yCyl, freq, sx, sy, rx, ry, truncateRatio )
%
% NOTE: For analytic cylinder DATA GENERATION with a circular array, cylCircArray() is much faster.
%
%c0 - background sound speed (m/s)
%cCyl - cylinder sound speed
%rho0 - background density (kg/m^3)
%rhoCyl - cylinder density
%attenCyl - cylinder attenuation (dB/cm)
%radCyl - cylinder radius (m)
%xCyl, yCyl - cylinder positions
%freq - frequency to use (Hz)
%sx, sy - arrays of source locations
%rx, ry - arrays of receiver locations
%truncateRatio - [optional] stopping parameter. Stops when the ratio between
%               the mean of the previous values and the next value is below
%               this value. Defaults to 1e-20 which is pretty good for most
%               cases.
%kMatScat - calculated scattering matrix. Source is taken to be a perfect
%           Green's function.
%
% Written by P. Huthwaite, July 2011
% Work derived from code by F. Simonetti, although with quite a lot of extra features.

    if nargin < 14
        truncateRatio = 1e-20;
    end

    nSrc = length(sx);
    nRec = length(rx);

    %account for positioning of cylinder by adjusting source and receiver locations
    sx = sx(:) - xCyl;
    sy = sy(:) - yCyl;
    rx = rx(:) - xCyl;
    ry = ry(:) - yCyl;

    attenWaveNumb = attenCyl/0.434294481/20./10.e-3;
    vc=1/(1/cCyl + 1i*attenWaveNumb/2/pi/freq);
    v=c0;
    rhoc=rhoCyl;
    rho=rho0;
    a=radCyl;

    f = freq;

    %get polar coords for receiver locations
    rr = sqrt(rx.^2+ry.^2);
    rTh = acos(rx./rr);
    rTh(ry < 0) = 2*pi - rTh(ry < 0);


    alpha=v*rho/vc/rhoc;
    k=2*pi*f/v;
    kc=2*pi*f/vc;
    ka=k*a;
    kca=kc*a;
    bigPi = exp(1i*pi/4)/sqrt(8*pi*k);


    kMatScat = zeros(nRec,nSrc);


    %kMatFig = figure;
    h = waitbar(0,'Calculating K matrix...');
    for sCnt = 1:nSrc
%         disp((sCnt-1)/nSrc*100)
        f = (sCnt-1)/nSrc;
        waitbar(f,h)
        if f > 0.95
            waitbar(f,h,'Nearly there!!')
        end
        sr = sqrt(sx(sCnt).^2 + sy(sCnt).^2);
        sTh = acos(sx(sCnt)./sr);
        if sy(sCnt) < 0
            sTh = 2*pi-sTh;
        end

        scat=zeros(nRec,1);
        curSum = 0;
        cnt = 0;
        %for m=-NN:NN
        while 1
            cnt = cnt + 1;
            if cnt == 1
                m = 0;
            elseif mod(cnt,2) == 0
                m = cnt/2;
            else
                m = -(cnt-1)/2;
            end
            
            Jm=besselj(m,ka);
            Jmc=besselj(m,kca);
            Jm_1=0.5*(besselj((m-1),ka)-besselj((m+1),ka));
            Jmc_1=0.5*(besselj((m-1),kca)-besselj((m+1),kca));
            Hm=besselh(m,1,ka);
            Hmc=besselh(m,1,kca);
            Hm_1=0.5*(besselh((m-1),1,ka)-besselh((m+1),1,ka));
            Hmc_1=0.5*(besselh((m-1),1,kca)-besselh((m+1),1,kca));
            HnkRs = besselh(m, 1, k * sr);
            HnkRr = besselh(m, 1, k .* rr);
            Dm_num=Jmc*Jm_1-alpha*Jmc_1*Jm;
            Dm_den=alpha*Jmc_1*Hm-Jmc*Hm_1;
            Dm=Dm_num./Dm_den;

            %point source conversion - use this rather than normal
            %coefficient to make it near field rather than far field (plane
            %wave) illumination
            Dm = Dm * ((-bigPi) / sqrt(2/(1i*pi*k)) * 1i^m * HnkRs);

            if isfinite(Dm) 
                scat=scat + 1i.^m .* Dm .* HnkRr(:) .* exp(1i*m.*(rTh(:)-sTh-pi));
            end
            
            currVal = abs(Dm);

            if (~isfinite(currVal))
                currVal = 0;
            end


            if (currVal / (curSum/cnt) < truncateRatio)
                %disp(m)
                break;
            end

            curSum = curSum + currVal;
        end
        kMatScat(:,sCnt) = scat(:);


%         figure(kMatFig)
%         imagesc(abs(kMatScat))
%         %imagesc(angle(kMatTot./kMatInc))
%         axis image
%         colorbar
    end
    %close(kMatFig);
    close(h);

end

