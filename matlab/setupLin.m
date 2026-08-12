pth= fileparts(mfilename('fullpath'));
cd(pth)
clear pth

mex CXXFLAGS="\$CXXFLAGS -fopenmp -pedantic" LDFLAGS="\$LDFLAGS -fopenmp" -I/usr/include/eigen3 beamformingCpp.cpp

