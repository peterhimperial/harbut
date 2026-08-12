pth= fileparts(mfilename('fullpath'));
cd(pth)
clear pth

mex CXXFLAGS="\$CXXFLAGS -fopenmp -pedantic" LDFLAGS="\$LDFLAGS -fopenmp" -Ieigen3 beamformingCpp.cpp

