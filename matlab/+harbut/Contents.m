% HARBUT diffraction and bent-ray time-of-flight tomography
%
% Public interface
%   harbut.reconstruct       - Complete HARBUT beamforming + BF-to-DT reconstruction.
%   harbut.beamform          - General-array beamforming stage.
%   harbut.bfToDt            - Beamformed-field to diffraction-tomography conversion.
%   harbut.tftReconstruct    - Bent-ray time-of-flight tomography with point arrays.
%   harbut.buildMex          - Build the shared C++ beamforming MEX implementation.
%
% Guided-wave interface (optional isotropic-plate layer)
%   harbut.guidedWave.velocities                 - A0/S0/SHn phase and group velocity.
%   harbut.guidedWave.thicknessFromGroupVelocity - Group-velocity to thickness map.
%   harbut.guidedWave.thicknessFromPhaseVelocity - Phase-velocity to thickness map.
%   harbut.guidedWave.elasticWaveSpeeds          - Material to wave-speed conversion.
%   harbut.guidedWave.elasticConstants           - Wave-speed to material conversion.
