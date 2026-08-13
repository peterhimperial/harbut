# HARBUT / time-of-flight tomography

This repository contains HARBUT together with the bent-ray time-of-flight tomography (TFT) stage historically used to generate a background model.

TFT and HARBUT are deliberately separate stages. HARBUT does **not** automatically consume the TFT output: callers may transform, parameterise or replace the background model between the stages. This is important for guided-wave applications where, for example, a measured group-velocity map may need to be converted to thickness and then to phase velocity before diffraction tomography.

Spatial fields are x-first throughout: an image has shape `(nx, ny)`, and point arrays use rows `[x y]`.

## MATLAB HARBUT interface

The simplest complete HARBUT call uses source and receiver point arrays:

```matlab
sources = [sx(:) sy(:)];
receivers = [rx(:) ry(:)];

[velocity, object, beamformed] = harbutReconstruct( ...
    kMat, freq, c0, sources, receivers, gx, gy, kLims);
```

An externally supplied background model can be included explicitly:

```matlab
[velocity, object, beamformed] = harbutReconstruct( ...
    kMat, freq, c0, sources, receivers, gx, gy, kLims, ...
    backgroundVelocity, bgGx, bgGy);
```

The two numerical stages remain available separately:

```matlab
beamformed = beamformingGenArray( ...
    kMat, freq, c0, sx, sy, rx, ry, gx, gy);
[velocity, object] = bfToDt(beamformed, gx, gy, c0, freq, kLims);
```

`kMat` is receiver-first/source-second, with size `(nReceivers, nSources)`.

## TFT interface

The point-array TFT interface mirrors the HARBUT coordinate convention:

```matlab
velocity = tftReconstruct( ...
    tMat, c0, sources, receivers, gx, gy, ...
    nIts, gradFact, epsTV, eps1, eps2);
```

An optional initial background can be supplied as `bgC, bgGx, bgGy`. The historical `timeOfFlight` function remains underneath this wrapper for compatibility.

`tMat` is receiver-first/source-second. The regularisation gradients and the travel-time data gradient are covered by finite-difference diagnostics in the test suite.

## Eikonal solver dependency

The fast-marching solver and ray projector are maintained separately in the `eikonal_solver` repository. Its MATLAB directory must be on the path for TFT and background-corrected HARBUT:

```matlab
travelTimes = eikonalField(slowness, dx, centre, sources);
projection = rayProject( ...
    travelTimes, dx, centre, sources, receivers, residuals, ds);
```

Travel-time fields have shape `(nx, ny, nSources)` with source last.

## Building the beamformer

The beamforming kernels live in `src/beamformingCore.cpp`; `matlab/beamformingCpp.cpp` is a thin MEX gateway.

From MATLAB:

```matlab
cd matlab
buildMex
```

The build uses C++17, OpenMP and Eigen. `buildMex` checks `EIGEN3_INCLUDE_DIR`, a historical local `eigen3/` directory, `/usr/include/eigen3`, and `/usr/local/include/eigen3`.

The compatibility wrappers `setupLin` and `setupWin` simply call `buildMex`.

## Tests

After building `beamformingCpp` and adding the separate eikonal solver to the MATLAB path:

```matlab
addpath tests/matlab
stats = runAllTests;
```

This runs the regularisation, TFT-gradient, beamformer, BF-to-DT and public-wrapper diagnostics followed by the frozen end-to-end regression comparison.

The regression reference should not be regenerated merely because code has been refactored. Regeneration is reserved for intentional, independently verified numerical changes.

## Repository layout

```text
matlab/          MATLAB public functions and MEX gateway
python/harbut/   Python public functions and extension gateway
src/             language-independent C++ beamforming core
tests/matlab/    MATLAB numerical and API diagnostics
tests/python/    Python/MATLAB cross-regression tests
tests/reference/ frozen regression fixture and comparator
examples/matlab/ legacy and example workflows
```

`beamformingCircularArray.m` and several supporting routines are retained for compatibility with historical workflows, but the general-array C++ path is the maintained HARBUT beamformer.

## Python interface

The Python package provides both HARBUT and bent-ray TFT. The HARBUT compiled extension calls the same `src/beamformingCore.cpp` used by MATLAB; the BF-to-DT filter and TFT optimiser/regularisation are implemented with NumPy. Both TFT and background-corrected HARBUT use the separately maintained `eikonal_solver` Python package.

Install from the repository root with:

```bash
python -m pip install -e .
```

Eigen 3 must be installed. On Ubuntu, `libeigen3-dev` provides the normal `/usr/include/eigen3` location; alternatively set `EIGEN3_INCLUDE_DIR`.

The homogeneous HARBUT interface is:

```python
import harbut
import numpy as np

sources = np.column_stack((sx, sy))
receivers = np.column_stack((rx, ry))

velocity, object_function, beamformed = harbut.reconstruct(
    k_mat, freq, c0, sources, receivers, gx, gy, k_limits
)
```

An externally generated background is supplied explicitly:

```python
velocity, object_function, beamformed = harbut.reconstruct(
    k_mat, freq, c0, sources, receivers, gx, gy, k_limits,
    background_velocity=background_velocity,
    background_gx=background_gx,
    background_gy=background_gy,
)
```

Background-corrected beamforming uses the separately installed `eikonal_solver` package. As in MATLAB, HARBUT does not automatically consume a TFT result: any group-velocity/thickness/phase-velocity mapping remains the caller's responsibility.

Python TFT uses the same receiver-first/source-second time matrix and point-array convention as MATLAB:

```python
tft_velocity = harbut.tft_reconstruct(
    t_mat, c0, sources, receivers, gx, gy,
    n_iterations=30, gradient_scale=2.0,
    tv_weight=0.0, first_weight=0.0, second_weight=0.0,
)
```

An externally supplied TFT starting model can be provided explicitly:

```python
tft_velocity = harbut.tft_reconstruct(
    t_mat, c0, sources, receivers, gx, gy,
    n_iterations=30, gradient_scale=2.0,
    background_velocity=initial_velocity,
    background_gx=initial_gx, background_gy=initial_gy,
)
```

The output of `tft_reconstruct` is intentionally **not** passed automatically to `harbut.reconstruct`. A guided-wave caller can therefore insert the required group-velocity -> thickness -> phase-velocity mapping between the two stages.

The HARBUT stages can also be called separately as `harbut.beamform(...)` and `harbut.bf_to_dt(...)`.

After installing the package with the test dependencies, the Python regression suite is:

```bash
python -m pip install -e '.[test]'
python -m pytest tests/python
```

The Python tests compare the NumPy/C++ results directly against the same frozen MATLAB regression fixture used by the MATLAB tests. TFT regularisation is checked both against MATLAB and by finite differences; when `eikonal_solver` is installed, the complete three-iteration Python TFT reconstruction is also compared against the frozen MATLAB TFT image.
