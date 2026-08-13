# Development and testing

## MATLAB

Build the beamformer from the `matlab/` directory:

```matlab
buildMex
```

The build requires Eigen 3 and a C++17 compiler with OpenMP support. On
Ubuntu/Debian, `libeigen3-dev` supplies Eigen in the standard location. The
`EIGEN3_INCLUDE_DIR` environment variable can be used for a non-standard
installation.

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
