clear

%general parameters
rArray = 20e-3;
nArray = 256;

c0 = 1500;
freq = 1.5e6;

alpha = (0:nArray-1)/nArray*2*pi;
tx = rArray*cos(alpha);
ty = rArray*sin(alpha);

%sources:
sx = tx;
sy = ty;
%receivers
rx = tx;
ry = ty;

%Here for demo purposes we do a subset of the array. Could also have two
%linear arrays.
% nArrayUse = 30;
% sx = tx(1:nArrayUse);
% sy = ty(1:nArrayUse);
% rx = tx(nArray/2+1:nArray/2+nArrayUse);
% ry = ty(nArray/2+1:nArray/2+nArrayUse);



%start by generating some test data
rCyl = 5e-3;
cCyl = 1550;

%can do a fully circular array, in which case this model is faster:
%kMatScat = cylCircArray(c0,cCyl,1000,1000,0,rCyl,rArray,nArray,freq);
kMatScat = cylArbArray(c0,cCyl,1000,1000,0,rCyl, 0, 0, freq, sx, sy, rx, ry);

%calculate a window to remove the large incident components near the source
D = genDist(sx,sy,rx,ry);
D2 = rArray*0.1;
D1 = D2/2;
Dwind = 0.5*(1-cos(pi*(D-D1)/(D2-D1)));
Dwind(D < D1) = 0;
Dwind(D > D2) = 1;

kMatInc = genIncKMat(sx,sy,rx,ry,c0,freq).*Dwind;

kMatTot = kMatScat+kMatInc;

figure
imagesc(angle(kMatTot./kMatInc))
axis image
title('Relative phase of total field')
xlabel('Source')
ylabel('Receiver')
colorbar
drawnow

%normally we'd use arrival times to do BRT, but here we just use phase
%since it's easier and in this case we don't have wrapping (low contrast)
tMat = angle(kMatTot./kMatInc)./2/pi/freq;



%make a grid for ray tomography
dlx = 1e-3; %spacing
nlx = round(rArray*2*1.1/dlx/2)*2+1; %number of pixels x (odd number)
nly = round(rArray*2*1.1/dlx/2)*2+1; %number of pixels y
clx = 0; %centre locations
cly = 0; 

glx = ((1:nlx)-(nlx+1)/2)*dlx+clx;
gly = ((1:nly)-(nly+1)/2)*dlx+cly;


%NOTE: the matlab directory from the separate eikonal_solver repository
%must be on the MATLAB path before running TFT/HARBUT:
brt = timeOfFlight(tMat,c0,sx,sy,rx,ry,glx,gly,30,2,0,0,0);

figure
cartimagesc(glx,gly,brt)
title('BRT image')


%%

%set the background image
bgImg = brt;
%bgImg = ones(nlx,nly)*c0; %standard DT

%make a grid for HARBUT
dpx = 0.25e-3; 
npx = round(rArray*2*1.2/dpx/2)*2+1; 
npy = round(rArray*2*1.2/dpx/2)*2+1; 
cpx = 0; 
cpy = 0; 

gpx = ((1:npx)-(npx+1)/2)*dpx+cpx;
gpy = ((1:npy)-(npy+1)/2)*dpx+cpy;

%beamforming algorithm
bfImg = beamformingGenArray(kMatTot,freq,c0,sx,sy,rx,ry,gpx,gpy,bgImg,glx,gly);


%define filter limits
kLims = [1.7 1.95];
%do BF to diffraction tomography
dtImg = bfToDt(bfImg,gpx,gpy,c0,freq,kLims,bgImg,glx,gly);

%tidy up around the transducers (NB can also do this to the BF image before filtering but
%need to do a bit of extra processing)
[GX, GY] = ndgrid(gpx,gpy);
GR = sqrt(GX.^2 + GY.^2);
r1 = 0.015;
r2 = 0.017;
wind1 = 0.5*(1+cos(pi*(GR-r1)/(r2-r1)));
wind1(GR < r1) = 1;
wind1(GR > r2) = 0;

dtImgTidy = dtImg.*wind1+c0*(1-wind1);

figure
cartimagesc(gpx,gpy,dtImgTidy)
caxis([1495 1555])
title('HARBUT image')

%This section can be iterated, updating the background each time, e.g.
%bgImg = interpImg(dtImg,gpx,gpy, glx,gly);
%background should probably be smoothed slightly though.
