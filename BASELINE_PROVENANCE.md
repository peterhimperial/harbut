# Baseline provenance

## Newer standalone files

These were supplied separately and take precedence over similarly named files in the older archive:

- `matlab/timeOfFlight.m`
- `matlab/bfToDt.m`
- `matlab/beamformingGenArray.m`
- `matlab/beamformingCircularArray.m`
- `matlab/beamformingCpp.cpp`
- `matlab/setupLin.m`
- `matlab/setupWin.m`

## Recovered from older `harbut.zip`

- derivative and regularisation helpers
- `genDist.m`
- `genIncKMat.m`
- `interpImg.m`
- the original end-to-end `harbut.m` demo
- cylinder scattering utilities used by that demo
- `cartimagesc.m` used by the demo

The eikonal/ray implementation contained in the old archive is intentionally omitted because it has been superseded by the separate `eikonal_solver` repository.
