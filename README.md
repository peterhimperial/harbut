# HARBUT / time-of-flight tomography

This repository contains HARBUT diffraction tomography together with the
bent-ray time-of-flight tomography (TFT) stage historically used to obtain a
background model. Maintained implementations are provided for MATLAB and
Python; both languages use the same C++ beamforming core.

TFT and HARBUT are deliberately **separate stages**. HARBUT does not
automatically consume the TFT output: callers may transform, parameterise or
replace the background model between the stages. This is particularly important
for guided-wave applications where a group-velocity map may need to be mapped
to thickness and then phase velocity before HARBUT.

Spatial arrays are x-first throughout. Point arrays contain `[x y]` rows and
measurement matrices are receiver-first/source-second. See
[`docs/CONVENTIONS.md`](docs/CONVENTIONS.md) for the complete data convention.

## Installation and eikonal capability

HARBUT has no mandatory dependency on `eikonal_solver`. Installing HARBUT
builds only HARBUT's beamforming extension. With HARBUT alone, homogeneous
beamforming and diffraction tomography are fully supported:

```bash
python -m pip install -e .
```

The separately maintained
[`eikonal-solver`](https://github.com/peterhimperial/eikonal-solver) repository
is required only for:

- bent-ray/time-of-flight tomography (TFT);
- beamforming through a spatially varying background;
- iterative HARBUT workflows whose later passes use reconstructed backgrounds.

Install the Python eikonal repository separately when those capabilities are
needed, for example with `python -m pip install -e /path/to/eikonal_solver`.
It is deliberately not a normal HARBUT dependency or a Git-based package
extra. Importing `harbut` and running homogeneous reconstruction do not import
it.

The initial public HARBUT release was validated with `eikonal-solver v0.1.0`.

Without eikonal, HARBUT is limited to one homogeneous DT pass. The current
public API exposes that pass as `harbut.reconstruct`; it does not contain a
separate iterative HARBUT orchestrator. Explicit TFT and background-corrected
calls report a dependency error rather than silently changing the calculation.

For MATLAB, add only HARBUT's `matlab/` directory and build its own MEX file:

```matlab
addpath('/path/to/harbut/matlab')
harbut.buildMex
```

For TFT or background-corrected propagation, separately run
`eikonal.buildMex` in the `eikonal_solver` repository and add that repository's
`matlab/` directory to the MATLAB path. `harbut.buildMex` never builds eikonal.

## Supported numerical path

The maintained beamformer is `harbut.beamform` in MATLAB and Python. Both call
`src/beamformingCore.cpp`, which contains
specialised kernels for distinct and colocated source/receiver arrays and for
homogeneous or background-corrected propagation.

Source and receiver arrays must each contain at least three finite, distinct
coordinates. The beamformer rejects geometry for which its neighbour-derived
transducer tangent is zero or non-finite.

A circular colocated array therefore already uses a specialised C++ overlap
kernel. The old pure-MATLAB `beamformingCircularArray.m` used a different,
simpler steering model and is not part of the maintained repository.

This is distinct from the **analytic cylinder forward model** in
`examples/matlab/`. `cylCircArray.m` exploits circular symmetry to generate
cylinder scattering data efficiently and is used by the principal worked
HARBUT example, `harbutCylinderExample.m`.

## MATLAB quick start

Add `matlab/` to the MATLAB path and build the beamformer once:

```matlab
addpath matlab
harbut.buildMex
```

The simplest HARBUT call is:

```matlab
sources = [sx(:) sy(:)];
receivers = [rx(:) ry(:)];

[velocity, object, beamformed] = harbut.reconstruct( ...
    kMat, freq, c0, sources, receivers, gx, gy, kLims);
```

With an externally supplied background:

```matlab
[velocity, object, beamformed] = harbut.reconstruct( ...
    kMat, freq, c0, sources, receivers, gx, gy, kLims, ...
    backgroundVelocity, bgGx, bgGy);
```

The stages can also be called separately:

```matlab
beamformed = harbut.beamform( ...
    kMat, freq, c0, sx, sy, rx, ry, gx, gy);
[velocity, object] = harbut.bfToDt(beamformed, gx, gy, c0, freq, kLims);
```

Bent-ray TFT uses the same point-array convention:

```matlab
velocity = harbut.tftReconstruct( ...
    tMat, c0, sources, receivers, gx, gy, ...
    nIts, gradFact, epsTV, eps1, eps2);
```

An optional TFT starting model may be supplied as `bgC, bgGx, bgGy`.

Runnable maintained examples are in `examples/matlab/`. In particular,
`harbutCylinderExample` is the main physical worked example: it generates an
analytic cylinder data set, obtains a TFT background and reconstructs it with
HARBUT.

## Python quick start

Eigen 3 is required to build the shared beamformer. On Ubuntu/Debian:

```bash
sudo apt install libeigen3-dev
```

A non-standard Eigen installation can be selected with `EIGEN3_INCLUDE_DIR`.

HARBUT:

```python
import harbut
import numpy as np

sources = np.column_stack((sx, sy))
receivers = np.column_stack((rx, ry))

velocity, object_function, beamformed = harbut.reconstruct(
    k_mat, freq, c0, sources, receivers, gx, gy, k_limits
)
```

Background-corrected HARBUT is explicit:

```python
velocity, object_function, beamformed = harbut.reconstruct(
    k_mat, freq, c0, sources, receivers, gx, gy, k_limits,
    background_velocity=background_velocity,
    background_gx=background_gx,
    background_gy=background_gy,
)
```

TFT:

```python
tft_velocity = harbut.tft_reconstruct(
    t_mat, c0, sources, receivers, gx, gy,
    n_iterations=30,
    gradient_scale=2.0,
    tv_weight=0.0,
    first_weight=0.0,
    second_weight=0.0,
)
```

The output of `tft_reconstruct` is intentionally not passed automatically to
`harbut.reconstruct`.

Runnable maintained examples are in `examples/python/`.

## Optional guided-wave utilities

Plate guided-wave calculations live in the optional `harbut.guided_wave` Python
submodule and MATLAB `harbut.guidedWave` package. The generic HARBUT/TFT implementation
does not depend on them.

Material properties may be supplied as `E, nu, rho` (the normal examples) or as
`cl, cs, rho`. The current lightweight solver provides A0 and S0 Rayleigh-Lamb
phase/group velocities and analytic SH modes (`SH0`, `SH1`, ...).

The velocity/thickness conversions remain explicit. Typical uses are:

```text
TFT group velocity -> thickness -> phase velocity -> HARBUT background
FWI phase velocity -> thickness -> phase velocity at the next inversion frequency
```

For example in Python:

```python
from harbut import guided_wave as gw

thickness = gw.thickness_from_group_velocity(
    group_velocity, 50e3, "A0", [7e-3, 13e-3],
    E=70e9, nu=0.33, rho=2700,
)
phase_velocity, _ = gw.velocities(
    50e3, thickness, "A0", E=70e9, nu=0.33, rho=2700
)

fwi_thickness = gw.thickness_from_phase_velocity(
    reconstructed_phase_velocity, 50e3, "A0", [7e-3, 13e-3],
    E=70e9, nu=0.33, rho=2700,
)
```

Both inverse mappings require explicit thickness bounds and reject a
non-monotonic branch rather than silently choosing one. See
[`docs/GUIDED_WAVE.md`](docs/GUIDED_WAVE.md).

## Eikonal solver dependency details

TFT and background-corrected HARBUT use the separately maintained public
[`eikonal-solver`](https://github.com/peterhimperial/eikonal-solver) repository.
The initial public HARBUT release was tested with its `v0.1.0` release.

MATLAB expects its current interfaces:

```matlab
travelTimes = eikonal.eikonalField(slowness, dx, centre, sources);
projection = eikonal.rayProject( ...
    travelTimes, dx, centre, sources, receivers, residuals, ds);
```

Python expects:

```python
import eikonal_solver as es
travel_times = es.solve(slowness, dx, centre, sources, order=2)
projection = es.project_rays(
    travel_times, dx, centre, sources, receivers, residuals, ds
)
```

Homogeneous HARBUT and BF-to-DT do not require the eikonal solver. Explicit
TFT and background-corrected HARBUT calls never discard requested inputs or
fall back silently when it is unavailable.

## Licence

HARBUT is distributed under the MIT licence. See [`LICENSE.md`](LICENSE.md).

## Tests

MATLAB, after building the MEX and adding `eikonal_solver` to the path:

```matlab
addpath tests/matlab
stats = runAllTests;
```

Python:

```bash
python -m pip install -e '.[test]'
python -m pytest tests/python -v
```

Shared C++ beamforming core (Linux):

```bash
tests/cpp/run.sh
```

The tests include finite-difference gradient checks, all four C++ beamforming
paths, input-order invariance, BF-to-DT analytic checks and cross-language
comparison against the frozen MATLAB fixture. The frozen reference should not
be regenerated merely because code has been refactored.

See [`docs/DEVELOPMENT.md`](docs/DEVELOPMENT.md) for build/test details.

## Repository layout

```text
matlab/          maintained MATLAB API and MEX gateway
python/harbut/   maintained Python package and extension gateway
src/             shared language-independent C++ beamforming core
examples/        maintained runnable MATLAB/Python examples
docs/            numerical conventions and development notes
tests/matlab/    MATLAB numerical/API diagnostics
tests/python/    Python and cross-language tests
tests/cpp/       direct shared-core regression test
tests/reference/ frozen regression fixture and comparator
```

The historical source provenance is recorded in `BASELINE_PROVENANCE.md`.
