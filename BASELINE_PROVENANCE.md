# Baseline provenance

This file records where the initial numerical material came from. The current
maintained API and repository layout have since been refactored and tested
against a frozen regression reference.

## Newer standalone files supplied at the baseline

- `matlab/timeOfFlight.m`
- `matlab/bfToDt.m`
- `matlab/beamformingGenArray.m`
- the original `beamformingCircularArray.m` (subsequently removed; the maintained C++ general-array beamformer includes a colocated-array path)
- `matlab/beamformingCpp.cpp`
- `matlab/setupLin.m`, `matlab/setupWin.m`

## Recovered from the older `harbut.zip`

The analytic cylinder scattering generators are retained as maintained example
material:

- `examples/matlab/cylCircArray.m`
- `examples/matlab/cylArbArray.m`

The old end-to-end demonstration has been replaced by the maintained
`examples/matlab/harbutCylinderExample.m`, which uses the current public APIs.
Old demo-only helpers (`genDist.m`, `genIncKMat.m`, `interpImg.m`,
`cartimagesc.m`) were removed once their required functionality was either no
longer needed or made local to the maintained example.

The derivative/regularisation helpers recovered from the old archive remain in
`matlab/` because they are still required by the maintained MATLAB TFT
implementation and are covered by finite-difference tests.

The eikonal/ray implementation contained in the old archive is intentionally
omitted because it has been superseded by the separate `eikonal_solver`
repository.
