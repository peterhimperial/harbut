# HARBUT / time-of-flight tomography

This repository contains the MATLAB implementation of HARBUT together with the time-of-flight tomography stage historically used with it.

The numerical eikonal solver and ray projector are maintained separately in the `eikonal_solver` repository and are dependencies of the time-of-flight and distorted-wave calculations here. They are deliberately not copied into this repository.

## Current baseline

The following files were supplied separately and are treated as the most recent versions at this baseline:

- `timeOfFlight.m`
- `bfToDt.m`
- `beamformingGenArray.m`
- `beamformingCircularArray.m`
- `beamformingCpp.cpp`
- `setupLin.m`, `setupWin.m`

Supporting MATLAB routines not supplied separately were recovered from the older `harbut.zip` distribution. The old end-to-end `harbut.m` script is retained as `examples/matlab/harbutLegacyDemo.m` for provenance and regression work; it is not the intended final API.

## Design direction

TFT and HARBUT remain in the same repository, but are separate stages. TFT output is not automatically passed to HARBUT: callers may transform or replace the background model between stages (for example when guided-wave group and phase velocity representations differ).

Spatial fields use x as the first array dimension and y as the second, consistent with the eikonal solver convention.

This initial commit is a behavioural baseline only. Function names, interfaces and package layout have intentionally not yet been modernised.
