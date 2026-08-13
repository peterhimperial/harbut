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
%
% Guided-wave utilities (optional isotropic-plate layer)
%   guidedWave.velocities                  - A0/S0/SHn phase and group velocity.
%   guidedWave.thicknessFromGroupVelocity  - Bounded group-velocity to thickness map.
%   guidedWave.thicknessFromPhaseVelocity  - Bounded phase-velocity to thickness map.
%   guidedWave.elasticWaveSpeeds           - E/nu/rho to cl/cs conversion/validation.
%   guidedWave.elasticConstants            - cl/cs/rho to E/nu conversion.
