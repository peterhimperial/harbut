function [ kMat, scat ] = cylCircArray( c0, cCyl, rho0, rhoCyl, attenCyl, radCyl, radArray, nArray, freq, truncateRatio)
%cylCircArray - analytically calculates the field scattered by a cylinder
%
%   [ kMatScat, scat ] = cylCircArray( c0, cCyl, rho0, rhoCyl, attenCyl, radCyl, radArray, nArray, freq, truncateRatio )
%
%c0 - background sound speed (m/s)
%cCyl - cylinder sound speed
%rho0 - background density (kg/m^3)
%rhoCyl - cylinder density
%attenCyl - cylinder attenuation (dB/cm)
%radArray - radius of the array (m)
%radCyl - cylinder radius (m)
%freq - frequency to use (Hz)
%truncateRatio - [optional] stopping parameter. Stops when the ratio between
%               the mean of the previous values and the next value is below
%               this value. Defaults to 1e-20 which is pretty good for most
%               cases.
%kMat - calculated scattering matrix. Source is taken to be a perfect
%           Green's function.
%scat - scattering amplitude (i.e. a single line of the k matrix)
%
% Written by P. Huthwaite, July 2011
% Work derived from code by F. Simonetti, although with quite a lot of extra features.

    if nargin < 10
        truncateRatio = 1e-20;
    end

    %convert from attenuation in dB per cm to wavenumber imaginary part
    attenWaveNumb = attenCyl/0.434294481/20./10.e-3;

    %speed of sound cylinder[m/s]
    %vc=cCyl;
    vc=1/(1/cCyl + 1i*attenWaveNumb/2/pi/freq);
    %speed of sound background[m/s]
    v=c0;
    %Density cylinder
    rhoc=rhoCyl;
    %Density background
    rho=rho0;
    %Radius of the cylinder [m]
    a=radCyl;
    %frequency range [Hz]
    %load('/home/ph104/work/imaging/DiffractionTomography/DATA/phantNoBGff.mat','f')
    %f = [750,800,850,900,1000,1200,1500]*1e+03;
    f = freq;
    %Array radius
    R=radArray;

    %Number of array elements [m]
    N=nArray;

    %f = 658e3;
    %nf=length(f);


    %k=2*pi*f/v;

    %phi=[0:2*pi/N:2*pi-2*pi/N];
    %theta=[0:2*pi/N:2*pi-2*pi/N];

    %P=ones(N,1)*phi;
    %T=theta'*ones(1,N);
    phi = (0:nArray-1)*2*pi/nArray;

    alpha=v*rho/vc/rhoc;


    k=2*pi*f/v;
    kc=2*pi*f/vc;
    kMat=zeros(N,N);
    scat=zeros(size(phi));
    ka=k*a;
    kca=kc*a;
    bigPi = exp(1i*pi/4)/sqrt(8*pi*k);
    %for m=-NN:NN
    curSum = 0;
    cnt = 0;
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
        HnkR = besselh(m, 1, k * R);
        Dm_num=Jmc*Jm_1-alpha*Jmc_1*Jm;
        Dm_den=alpha*Jmc_1*Hm-Jmc*Hm_1;
        Dm=Dm_num./Dm_den;

        %point source conversion
        Dm = Dm * ((-bigPi) / sqrt(2/(1i*pi*k)) * 1i^m * HnkR);
        %reciprocal for far field
        %Dm = Dm * 1/(1 / sqrt(2/(1i*pi*k)) * 1i^m * HnkR);

        %K0=K0-Dm*cos(m*(T-P-pi));
        if isfinite(Dm) 
            scat=scat + 1i.^m .* Dm .* HnkR .* exp(1i*m.*(phi-pi));
            %kMat=kMat + 1i.^m .* Dm .* HnkR .* exp(1i*m.*(T-P-pi));
            %K0=K0 + sqrt(2/(1i*pi*k)) * Dm .* exp(1i*m.*(T-P-pi));
        end
        
        currVal = abs(1i.^m .* Dm .* HnkR);
        
        if (~isfinite(currVal))
            currVal = 0;
        end
    

        if (currVal / (curSum/cnt) < truncateRatio)
            %disp(m)
            break;
        end

        curSum = curSum + currVal;
    end
    %unravel
    for illCnt = 1:nArray
        kMat(:,illCnt) = [scat(nArray-illCnt+2:nArray) scat(1:nArray-illCnt+1)];
    end
end