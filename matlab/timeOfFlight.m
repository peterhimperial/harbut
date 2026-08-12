function [ tftVel ] = timeOfFlight( tMat, c0, sx, sy, rx, ry, gx, gy, nIts, gradFact, epsTV, eps, eps2, bgC, bgGx, bgGy  )
%timeOfFlight - perform time of flight tomography imaging algorithm
%
%   [ tftVel ] = timeOfFlight( tMat, c0, sx, sy, rx, ry, gx, gy, nIts, gradFact, epsTV, eps, eps2, bgC, bgGx, bgGy )
%
%tftVel - image produced, x first dimension, y second
%tMat - matrix of (relative) arrival times for each send receive 
%       pair; first dim receiver, second source
%       NOTE: NaN values are ignored. This is convenient if you have
%       certain signals that you don't want the algorithm to attempt to
%       fit.
%c0 - background sound speed
%sx, sy, rx, ry - source and receiver coordinates. Each is a vector.
%gx, gy - grid line locations (evenly spaced)
%nIts - number of iterations
%gradFact - fudge factor to multiply by the gradient. Use to adjust rate of
%convergence.
%epsTV, eps, eps2 - parameters for smoothing. epsTV is weighting for TV regularisation, 
%eps is weighting for first derivative regularisation, eps2 for second 
%derivative. Set to 0 if unwanted.
%bgC, bgGx, bgGy - optional, starting background values and grid lines
%
% Written by P. Huthwaite, June 2011
% Regularisation added September 2011 (PH)

    requireEikonalSolver(true);

    doImg = 1;
    
    npx = length(gx);
    npy = length(gy);
    dpx = gx(2)-gx(1);
    cpx = mean(gx);
    cpy = mean(gy);
    centre = [cpx cpy];
    sources = [sx(:) sy(:)];
    receivers = [rx(:) ry(:)];
    
%     mpy = round((npy+1)/2);

    %maybe this could be optimised for performance, but this value is fine
    %for now. It's the distance along the ray that we step each time.
    ds = dpx*.5;
    
    %set up incident (background) field
    tftVel = ones(npx,npy)*c0;
    s = 1./tftVel;

    %get distortion for inc field
    dist = eikonalField(s,dpx,centre,sources);

    nSrc = length(sx);
    nRec = length(rx);
    
    %interpolate arrival times at transducer locotions from field 
    tMatInc = zeros(size(tMat));
    for cnt = 1:nSrc
        tMatInc(:,cnt) = interp2(gx,gy,squeeze(dist(:,:,cnt)).',rx,ry);
    end
   
    if nargin == 13
        %First guess is that the background is homogeneous, so first set of 
        %tt estimates (relative to incident field) is zero.
        %Therefore the first set of residuals is the given tt values.
        resMat = tMat;
    else
        % first guess is the background given
        [GX, GY] = ndgrid(gx,gy);
        tftVel = interp2(bgGy, bgGx, bgC,GY,GX,'*linear',c0);
        s = 1./tftVel;
        dist = eikonalField(s,dpx,centre,sources);
        
        tMatTest = zeros(size(tMat));
        for cnt = 1:nSrc
            tMatTest(:,cnt) = interp2(gx,gy,squeeze(dist(:,:,cnt)).',rx,ry);
        end
        
        resMat = tMat - (tMatTest - tMatInc);
    end

    [R, gradR] = getGrad2nd(s,dpx);
    [F, gradF] = getGrad1st(s,dpx);
    
    resMat(~isfinite(resMat)) = 0;
        
    costFn = sum(sum(resMat.^2)) + R*eps2 + F*eps;
    
    grad = rayProject(dist,dpx,centre,sources,receivers,-resMat,ds) + gradR*eps2 + gradF*eps;
    
%     grad(:,mpy) = 0;
    
    descDir = zeros(size(s));

    %line search constants
    beta = 0.7;
    alpha = 0.15;

    disp(costFn)
    
    if doImg
        imFig = figure;
    end
    s0 = 1/c0;
    
    itCnt = 0;
    t = 1;
    while 1
        itCnt = itCnt+1;
        
        disp(itCnt)
        if itCnt > 1
            gammaNum = sum(sum(grad.^2));
            gamma = gammaNum/gammaNumPrev;
            gammaNumPrev = gammaNum;
        else
            gammaNum = sum(sum(grad.^2));
            gamma = 0;
            gammaNumPrev = gammaNum;
        end

        descDir = -grad*gradFact + gamma*descDir;

        mu = sum(sum(descDir.*grad));

        
        lineSearchCnt = 0;
        while 1
            lineSearchCnt = lineSearchCnt + 1;
            sTest = s+descDir*t;
            sTest(sTest < 0) = 1./c0;

            if doImg
                if ~ishandle(imFig)
                    break
                end
                
                figure(imFig)
                cartimagesc(1./sTest)
                axis image
                colorbar
                drawnow
                %break
            end

            dist = eikonalField(sTest,dpx,centre,sources);

            %interpolate arrival times at transducer locations from field 
            tMatTest = zeros(size(tMat));
            for cnt = 1:nSrc
                tMatTest(:,cnt) = interp2(gx,gy,squeeze(dist(:,:,cnt)).',rx,ry);
            end

            resMatTest = tMat - (tMatTest - tMatInc);
            resMatTest(~isfinite(resMatTest)) = 0;
            
            [R, ~] = getGrad2nd(sTest,dpx);
            [F, ~] = getGrad1st(sTest,dpx);
            [TV, ~] = getGradTotVar(sTest);

            costFnTest = sum(sum(resMatTest.^2))+R*eps2+F*eps+TV*epsTV;
            fprintf('\t%d, %g\n',lineSearchCnt,costFnTest)
            if costFnTest < costFn + alpha*t*mu
                break
            end
            if lineSearchCnt > 5
                %stuck in a rut - reset direction to gradient
                descDir = -grad*gradFact;
                costFnTest = costFn;
                resMatTest = resMat;
                sTest = s;
                
                break
            end
            t = t*beta;
            

        end
%         if ~ishandle(imFig)
%             break
%         end
        
        costFn = costFnTest;
        disp(costFn)
        resMat = resMatTest;
        s = sTest;
         %s(s < s0) = s0;
         %s = (s.*fact3+s0*(1-fact3))*0.5+s*0.5;
         
        costMean = sum(abs(resMatTest(:)))./nSrc./nRec
        
        if itCnt == nIts %|| costMean < 1/150e3/80
            break
        end
        
        [~, gradR] = getGrad2nd(s,dpx);
        [~, gradF] = getGrad1st(s,dpx);
        [~, gradTV] = getGradTotVar(s);

%         if (itCnt < 5) 
%             gradR(:,gy<-0.04) = 0;
%         end
        
        grad = rayProject(dist,dpx,centre,sources,receivers,-resMat,ds) + gradR*eps2 + gradF*eps + gradTV*epsTV;
        
        
%         grad(:,mpy) = 0;
    end
    tftVel = 1./s;

    if doImg ~= 0 && ishandle(imFig)
        close(imFig);
    end

%     figure
%     imagesc(tMatTest - tMatInc)
%     axis image
%     colorbar


end

