function [ img ] = beamformingGenArray( kMat, freq, c0, sx, sy, rx, ry,  gx, gy, bgC, bgGx, bgGy )
%beamformingGenArray - beamforming for arbitrary general arrays
%
% img = beamformingGenArray( kMat, freq, c0, sx, sy, rx, ry,  gx, gy, bgC, bgGx, bgGy )
%
%img - the BF image produced
%kMat - the k matrix. First dim receiver, second source.
%freq - frequency
%c0 - background sound speed
%sx, sy - vectors of source transducer x and y coords
%rx, ry - vectors of receiver transducer x and y coords
%gx, gy - grid line locations (evenly spaced)
%bgC, bgGx, bgGy - optional background image and grid lines
%
%Automatically switches to using the fast C++ code if it is available.
%
% Written by P. Huthwaite June 2011

    %put everything into columns
    sx = sx(:);
    sy = sy(:);
    rx = rx(:);
    ry = ry(:);    
    
    %perform check to ensure that arrays go in right direction
    %xMean = mean([sx(:).' rx(:).']);
    %yMean = mean([sy(:).' ry(:).']);
    xMean = mean(gx);
    yMean = mean(gy);

    sRel = (sx - xMean) + (sy - yMean)*1i;
    rRel = (rx - xMean) + (ry - yMean)*1i;
    
    %sxRel = sx - xMean;
    %syRel = sy - yMean;
    %rxRel = rx - xMean;
    %ryRel = ry - yMean;
    
    %sr = sqrt(sxRel.^2 + syRel.^2);
    %rr = sqrt(rxRel.^2 + ryRel.^2);
    
    %sAlpha = acos(sxRel./sr);
    %rAlpha = acos(rxRel./rr);

    %sAlpha(syRel < 0) = 2*pi - sAlpha(syRel < 0);
    %rAlpha(ryRel < 0) = 2*pi - rAlpha(ryRel < 0);
    
    %range 0 to 2 pi
    %sAlpha = mod(sAlpha - sAlpha(1)+4*pi,2*pi);
    %rAlpha = mod(rAlpha - rAlpha(1)+4*pi,2*pi);
    sAlpha = angle(sRel./sRel(1));
    rAlpha = angle(rRel./rRel(1));
    

    if (~issorted(sAlpha))
        disp('Warning: sources are not in correct order - sorting')
       
        [~, sInd] = sort(sAlpha);
        sx = sx(sInd);
        sy = sy(sInd);
        kMat = kMat(:,sInd);
    end

    if (~issorted(rAlpha))
        disp('Warning: receivers are not in correct order - sorting')
        
        [~, rInd] = sort(rAlpha);
        rx = rx(rInd);
        ry = ry(rInd);
        kMat = kMat(rInd,:);
    end
    
    %done sorting
    
%     figure
%     plot(sx(1:40),sy(1:40),'kx')
%     axis equal
%     return

    %Error checking
    sDiff = sqrt((sx(2:end)-sx(1:end-1)).^2+(sy(2:end)-sy(1:end-1)).^2);
    
    meanDiff = median(sDiff);
    if (0 == 1 && sum(sDiff > meanDiff*10) >= 1)
        %figure
        %plot(sx,sy,'kx')
        badVals = find(sDiff > meanDiff*10)
        sDiff(badVals)
        [sx(badVals) sx(badVals+1)]
        [sy(badVals) sy(badVals+1)]
        meanDiff
        
        %sInd
        error('Error - large gap detected in the source array.')
    end

    rDiff = sqrt((rx(2:end)-rx(1:end-1)).^2+(ry(2:end)-ry(1:end-1)).^2);
    
    meanDiff = median(rDiff);
    if ( 0 == 1 && sum(rDiff > meanDiff*10) >= 1)
        error('Error - large gap detected in the receiver array.')
    end


    nSrc = length(sx);
    nRec = length(rx);
    
    [nRecK, nSrcK] = size(kMat);
    
    if (nRecK ~= nRec)
        error('Number of receiver locations defined does not match k matrix')
    end
    
    if (nSrcK ~= nSrc)
        error('Number of source locations defined does not match k matrix')
    end
    
    kMat(~isfinite(kMat)) = 0;
    
    %run fast c++ version if possible
    if 1==1 && exist('beamformingCpp','file') == 3
        disp('Optimised C++ code found. Using it!')
        drawnow
        if nargin == 9
            npx = length(gx);
            npy = length(gy);
            dpx = abs(gx(2)-gx(1));
            cpx = mean(gx);
            cpy = mean(gy);

            img = beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, npx, npy, dpx, cpx, cpy, [], 0);
            return
        elseif nargin == 12
            requireEikonalSolver(false);

            %interpolate background
            [GX, GY] = ndgrid(gx,gy);
            bgResamp = interp2(bgGy, bgGx, bgC,GY,GX,'*linear',c0);

            %generate distortion fields
            npx = length(gx);
            npy = length(gy);
            dpx = gx(2)-gx(1);
            cpx = mean(gx);
            cpy = mean(gy);
            centre = [cpx cpy];
            sources = [sx(:) sy(:)];
            receivers = [rx(:) ry(:)];
            
            %check if they overlap
            lambda = c0/freq;
            if length(sx) == length(rx) && sum(abs(sx(:)-rx(:))) < lambda*0.001 && sum(abs(sy(:)-ry(:))) < lambda*0.001
                overlap = 1;
            else
                overlap = 0;
            end
            %disp(overlap)
            
            if overlap == 0
                disp('Generating source distortion fields...')
                drawnow

                %omega = 2*pi*freq;
                distS = eikonalField(1./bgResamp,dpx,centre,sources) - ...
                        eikonalField(1./c0*ones(size(bgResamp)),dpx,centre,sources);
                %pS = exp(-1i*omega*distS);
                %clear distS

                disp('Generating receiver distortion fields...')
                drawnow
                distR = eikonalField(1./bgResamp,dpx,centre,receivers) - ...
                        eikonalField(1./c0*ones(size(bgResamp)),dpx,centre,receivers);
                %pR = exp(-1i*omega*distR);
                %clear distR

                disp('Performing BF...')
                drawnow
                %tic
                img = beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, npx, npy, dpx, cpx, cpy, [], 0, distS, distR);
                %toc
            else
                disp('Generating distortion fields...')
                drawnow
                dist = eikonalField(1./bgResamp,dpx,centre,sources) - ...
                       eikonalField(1./c0*ones(size(bgResamp)),dpx,centre,sources);

                disp('Performing BF...')
                drawnow
                %tic
                img = beamformingCpp(kMat, freq, c0, sx, sy, rx, ry, npx, npy, dpx, cpx, cpy, [], 0, dist);
                %toc
            end
            return
        end
    end
    
    diffx = sx-circshift(sx,1);
    diffy = sy-circshift(sy,1);
       
    diffl = sqrt(diffx.^2+diffy.^2);
    
    m = median(diffl);
    
    %find the gaps!
    gapVals = (diffl > m*10);
    
    %check for consecutive gaps - this will be a problem
    if sum(gapVals.* circshift(gapVals,1) > 0)
        gapVals
        diffl
        m
        error('Multiple adjacent large gaps - poorly defined source array')
    end
    
    preDiffsx = diffx;
    preDiffxShift = circshift(diffx,-1);
    preDiffsx(gapVals) = preDiffxShift(gapVals);
    
    gapValsPost = circshift(gapVals,-1);
    
    postDiffsx = circshift(diffx,-1);
    postDiffxShift = circshift(diffx,0);
    postDiffsx(gapValsPost) = postDiffxShift(gapValsPost);
        
    preDiffsy = diffy;
    preDiffyShift = circshift(diffy,-1);
    preDiffsy(gapVals) = preDiffyShift(gapVals);
    
    postDiffsy = circshift(diffy,-1);
    postDiffyShift = circshift(diffy,0);
    postDiffsy(gapValsPost) = postDiffyShift(gapValsPost);
    
    
%     sxb = sx - preDiffsx*0.25;
%     syb = sy - preDiffsy*0.25;
%     
%     sxa = sx + postDiffsx*0.25;
%     sya = sy + postDiffsy*0.25;
%     
%     figure
%     plot(sx,sy,'k.')
%     hold on
%     plot(sxb,syb,'r.')
%     plot(sxa,sya,'b.')
    
    
    %do same for receivers
    
    diffx = rx-circshift(rx,1);
    diffy = ry-circshift(ry,1);
       
    diffl = sqrt(diffx.^2+diffy.^2);
    
    %m = median(diffl);
    %use mean because much easier to calculate in C++
    m = mean(diffl);
    
    %find the gaps!
    gapVals = (diffl > m*10);
    
    %check for consecutive gaps - this will be a problem
    if sum(gapVals.* circshift(gapVals,1) > 0)
        gapVals
        diffl
        m
        error('Multiple adjacent large gaps - poorly defined receiver array')
    end
    
    preDiffrx = diffx;
    preDiffxShift = circshift(diffx,-1);
    preDiffrx(gapVals) = preDiffxShift(gapVals);
    
    gapValsPost = circshift(gapVals,-1);
    
    postDiffrx = circshift(diffx,-1);
    postDiffxShift = circshift(diffx,0);
    postDiffrx(gapValsPost) = postDiffxShift(gapValsPost);
        
    preDiffry = diffy;
    preDiffyShift = circshift(diffy,-1);
    preDiffry(gapVals) = preDiffyShift(gapVals);
    
    postDiffry = circshift(diffy,-1);
    postDiffyShift = circshift(diffy,0);
    postDiffry(gapValsPost) = postDiffyShift(gapValsPost);
    

    rxb = rx - preDiffrx*0.25;
    ryb = ry - preDiffry*0.25;
    
    rxa = rx + postDiffrx*0.25;
    rya = ry + postDiffry*0.25;
    
    figure
    plot(rx,ry,'k.')
    hold on
    plot(rxb,ryb,'r.')
    plot(rxa,rya,'b.')
    
    

    bxs = (preDiffsx+postDiffsx)*0.5;
    bys = (preDiffsy+postDiffsy)*0.5;
    
    bxr = (preDiffrx+postDiffrx)*0.5;
    byr = (preDiffry+postDiffry)*0.5;
    

    k0 = 2*pi*freq/c0;
    bigPi = exp(1i*pi/4)/sqrt(8*pi*k0);

    kMat = kMat./(bigPi.^2);

    img = zeros(length(gx), length(gy));
    
    dpx = gx(2)-gx(1);

    
%     figure
%     plot(rx,ry,'bx')
%     hold on
%     plot(mrx,mry,'r.')
%     return
    
    %angMax = 70/360*2*pi;
    %angSlope = 25 / 360 * 2*pi;
    
%     if nargin == 9
%         beamTh = 0;
%         beam = 0;
%     end
    if nargin == 9
        %transducer not directional
        hwt = waitbar(0,'Performing BF algorithm...');
        for xp=1:length(gx)
            waitbar(xp/length(gx))
            xl = gx(xp);
            axs = xl-sx;
            xsqS = axs.^2;
            axr = xl-rx;
            xsqR = axr.^2;
            %ang = atan((xl-sx)./d);

            for yp=1:length(gy)
                yl = gy(yp);
                
                ays = yl-sy;
                ayr = yl-ry;
                
                scross=axs.*bys - ays.*bxs;
                rcross=axr.*byr - ayr.*bxr;

                rs = sqrt(xsqS + (yl-sy).^2);
                rr = sqrt(xsqR + (yl-ry).^2);

                sAngProj = abs(scross)./(rs+dpx*0.01).^2;
                rAngProj = abs(rcross)./(rr+dpx*0.01).^2;
                
%                angDot = axr*axs.' + ayr*ays.';
%                costheta = angDot./(rr*rs.');
%                W = sqrt(1-costheta.^2);
                
                gzInc = sqrt(rs).*(exp(-1i*k0*rs)).*sAngProj;
                gzRec = sqrt(rr).*(exp(-1i*k0*rr)).*rAngProj;
                
                %gzInc = (exp(-1i*k0*rs)).*sAngProj;
                %gzRec = (exp(-1i*k0*rr)).*rAngProj;

                %gzInc = (exp(-1i*k0*rs)).*srcAngFact;
                %gzRec = (exp(-1i*k0*rr)).*recAngFact;

                %gzInc = 1./sqrt(rs).*(exp(-1i*k0*rs)).*srcAngFact;
                %gzRec = 1./sqrt(rr).*(exp(-1i*k0*rr)).*recAngFact;

                %img(xp,yp) = gzRec.' * ((kMat.*W) * gzInc);
                img(xp,yp) = gzRec.' * ((kMat) * gzInc);
            end
        end
        close(hwt)
    elseif nargin == 12
        requireEikonalSolver(false);
        %we have a background
        
        %interpolate background
        [GX, GY] = ndgrid(gx,gy);
        bgResamp = interp2(bgGy, bgGx, bgC,GY,GX,'*linear',c0);

        %generate distortion fields
        dpx = gx(2)-gx(1);
        cpx = mean(gx);
        cpy = mean(gy);
        centre = [cpx cpy];
        sources = [sx(:) sy(:)];
        receivers = [rx(:) ry(:)];
        omega = 2*pi*freq;
        distS = eikonalField(1./bgResamp,dpx,centre,sources) - ...
                        eikonalField(1./c0*ones(size(bgResamp)),dpx,centre,sources);
        pS = exp(-1i*omega*distS);
        clear distS

        distR = eikonalField(1./bgResamp,dpx,centre,receivers) - ...
                        eikonalField(1./c0*ones(size(bgResamp)),dpx,centre,receivers);
        pR = exp(-1i*omega*distR);
        clear distR
        
        %transducer not directional
        hwt = waitbar(0,'Performing BF algorithm...');
        for xp=1:length(gx)
            waitbar(xp/length(gx))
            xl = gx(xp);
            axs = xl-sx;
            xsqS = axs.^2;
            axr = xl-rx;
            xsqR = axr.^2;
            %ang = atan((xl-sx)./d);

            for yp=1:length(gy)
                yl = gy(yp);
                
                ays = yl-sy;
                ayr = yl-ry;
                
                scross=axs.*bys - ays.*bxs;
                rcross=axr.*byr - ayr.*bxr;

                rs = sqrt(xsqS + (yl-sy).^2);
                rr = sqrt(xsqR + (yl-ry).^2);

                sAngProj = scross./(rs+dpx*0.01).^2;
                rAngProj = rcross./(rr+dpx*0.01).^2;
                
                gzInc = sqrt(rs).*(exp(-1i*k0*rs)).*sAngProj.*squeeze(pS(xp,yp,:));
                gzRec = sqrt(rr).*(exp(-1i*k0*rr)).*rAngProj.*squeeze(pR(xp,yp,:));

                %gzInc = (exp(-1i*k0*rs)).*srcAngFact;
                %gzRec = (exp(-1i*k0*rr)).*recAngFact;

                %gzInc = 1./sqrt(rs).*(exp(-1i*k0*rs)).*srcAngFact;
                %gzRec = 1./sqrt(rr).*(exp(-1i*k0*rr)).*recAngFact;

                img(xp,yp) = gzRec.' * (kMat * gzInc);
            end
        end
        close(hwt)

    else
        disp('Incorrect number of arguments.')
        disp(nargin)
    end

end

