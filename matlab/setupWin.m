pth= fileparts(mfilename('fullpath'));
cd(pth)
clear pth

mex COMPFLAGS="$COMPFLAGS /openmp" -Ieigen3 beamformingCpp.cpp

