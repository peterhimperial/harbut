# Tests

The test suite separates numerical diagnostics from frozen software regression.

Run the full MATLAB suite from the repository root with:

```matlab
addpath tests/matlab
stats = runAllTests;
```

The suite contains:

- finite-difference checks for first-, second- and TV-regularisation gradients;
- a finite-difference check of the TFT travel-time/data-misfit gradient;
- coverage of the homogeneous/distorted and overlap/non-overlap C++ beamforming paths, including the directional-beam branch;
- analytic checks on the BF-to-DT Fourier filter, its historical DC treatment and background-model composition;
- equivalence checks for the point-array `harbutReconstruct` convenience wrapper;
- comparison against the frozen end-to-end MATLAB regression reference in `tests/reference/`.

The frozen reference should only be regenerated after an intentional numerical change has been independently justified and tested.

## Python tests

After installing the package from the repository root:

```bash
python -m pip install -e '.[test]'
python -m pytest tests/python
```

These tests use the same frozen MATLAB `.mat` fixture to cross-check the C++ beamformer, NumPy BF-to-DT implementation, high-level Python HARBUT wrapper, TFT regularisation and the full Python TFT inversion. Tests that require propagation are skipped if the separate `eikonal_solver` Python package is not installed. The three-iteration MATLAB/Python TFT comparison uses a 0.003 m/s absolute tolerance; the current observed maximum difference is about 0.002 m/s.
