% HARBUT / bent-ray time-of-flight tomography
%
% Maintained public interfaces
%   harbutReconstruct     - Complete HARBUT beamforming + BF-to-DT reconstruction.
%   tftReconstruct        - Bent-ray time-of-flight tomography with point arrays.
%   beamformingGenArray   - General-array beamforming stage.
%   bfToDt                - Beamformed-field to diffraction-tomography conversion.
%
% Build/dependency helpers
%   buildMex              - Build the shared C++ beamforming MEX implementation.
%   requireEikonalSolver  - Check the separate eikonal_solver MATLAB dependency.
%
% Historical compatibility
%   timeOfFlight          - Historical TFT implementation used by tftReconstruct.
