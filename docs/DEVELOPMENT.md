# Development and testing

## MATLAB

Add the repository's `matlab/` directory and build the beamformer:

```matlab
addpath matlab
harbut.buildMex
```

The build requires Eigen 3 and a C++17 compiler with OpenMP support. On
Ubuntu/Debian, `libeigen3-dev` supplies Eigen in the standard location. The
`EIGEN3_INCLUDE_DIR` environment variable can be used for a non-standard
installation.

`harbut.buildMex` builds only HARBUT's internal beamforming gateway. The
separate public
[`eikonal-solver`](https://github.com/peterhimperial/eikonal-solver) repository
must be built with `eikonal.buildMex` and added to the MATLAB path only for TFT
and background-corrected propagation. The initial public HARBUT release was
validated with `eikonal-solver v0.1.0`.

With the separate `eikonal_solver` MATLAB directory on the path, run:

```matlab
addpath tests/matlab
stats = runAllTests;
```

The frozen reference in `tests/reference/` should only be regenerated for an
intentional, independently verified numerical change.

## Python

Install the package and test dependencies from the repository root:

```bash
python -m pip install -e '.[test]'
python -m pytest tests/python -v
```

TFT and background-corrected HARBUT require the separately maintained
`eikonal_solver` Python package. Homogeneous HARBUT and BF-to-DT do not.
The dependency is imported lazily and is intentionally absent from
`install_requires` and package extras.

## Shared C++ beamforming core

MATLAB and Python are gateways onto the same entry point in
`src/beamformingCore.cpp`. The core decides internally whether source and
receiver arrays are colocated and whether distortion fields are present; the
gateways only convert their language-specific arrays into the core data model.

A standalone C++ regression test exercises general/colocated and
homogeneous/distorted calculations, the directional-beam branch and core input
validation. On Linux with Eigen installed:

```bash
tests/cpp/run.sh
```

For a non-standard Eigen location:

```bash
EIGEN3_INCLUDE_DIR=/path/to/eigen3 tests/cpp/run.sh
```

The C++ test includes numerical snapshots taken before the single-core refactor.
It complements, rather than replaces, the MATLAB/Python frozen-reference tests.

## Source distribution

`MANIFEST.in` explicitly includes the shared C++ core and Python extension
source so source distributions can rebuild the compiled beamformer. A source
archive can be checked with:

```bash
python setup.py sdist
```

## Numerical changes

Refactors should first pass the analytic/finite-difference tests and then the
frozen MATLAB regression. Cross-language tests compare the Python results with
the same MATLAB reference fixture. Numerical reference files should not be
updated merely to make a refactor pass.

## Guided-wave numerical layer

The optional guided-wave functions are pure MATLAB/NumPy code and add no build
dependency. Their tests cover material conversion, A0/S0 Rayleigh-Lamb reference
values, low-frequency limits, analytic SH cutoffs and both phase- and
group-velocity/thickness round trips. Higher-order Lamb modes are not currently
part of this solver.
