# Tests

The test suite separates numerical diagnostics from frozen software regression.

## MATLAB

From the repository root, after building the beamformer and making the separate
`eikonal_solver` MATLAB functions available:

```matlab
addpath tests/matlab
stats = runAllTests;
```

The suite contains:

- finite-difference checks for first-, second- and TV-regularisation gradients;
- a finite-difference check of the TFT travel-time/data-misfit gradient;
- homogeneous/distorted and overlap/non-overlap C++ beamforming coverage;
- the directional-beam branch and source/receiver input-order invariance;
- analytic checks of the BF-to-DT filter, historical DC treatment and
  background composition;
- equivalence checks for the point-array `harbut.reconstruct` wrapper;
- guided-wave material conversion, A0/S0/SH dispersion and bounded phase/group velocity-thickness mappings;
- comparison against the frozen end-to-end MATLAB reference.

## Python

```bash
python -m pip install -e '.[test]'
python -m pytest tests/python -v
```

Python tests use the same frozen MATLAB `.mat` fixture to cross-check the shared
C++ beamformer, NumPy BF-to-DT implementation, HARBUT wrapper, TFT
regularisation and the full Python TFT inversion. They also cover public input
validation, beamforming input-order invariance, and the optional guided-wave
material/dispersion/mapping layer.

## C++ core

The shared core has a direct regression test independent of MATLAB and Python:

```bash
tests/cpp/run.sh
```

It covers general/colocated and homogeneous/distorted execution, directional
beam handling, numerical snapshots and core-level distortion validation. Set
`EIGEN3_INCLUDE_DIR` if Eigen is not installed in a standard system location.

Tests requiring propagation are skipped if the separate `eikonal_solver`
Python package is not installed. The three-iteration MATLAB/Python TFT
comparison uses a 0.003 m/s absolute tolerance; the current observed maximum
difference is about 0.002 m/s.

Small dependency-boundary tests additionally force eikonal lookup to fail
without uninstalling it. They verify that homogeneous reconstruction remains
available and that explicit TFT/background-corrected calls fail clearly.

The frozen reference should only be regenerated after an intentional numerical
change has been independently justified and tested.
