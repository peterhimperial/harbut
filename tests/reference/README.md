# Regression references

These files freeze representative outputs from the current MATLAB/C++ HARBUT implementation before it is refactored.

They are **software regression fixtures**, not claims of numerical accuracy.

The fixture covers:

- a small three-iteration TFT reconstruction from synthetic travel-time data;
- general-array beamforming using the internal MEX, both with a homogeneous background and with eikonal distortion fields;
- the `harbut.bfToDt` filtering stage, both with and without a supplied background image;
- the first-derivative, second-derivative and total-variation regularisation cost/gradient routines used by TFT.

Generate the baseline once, while the current implementation is still in place:

```matlab
addpath matlab
addpath tests/reference
generateRegressionReference
```

Commit `harbut_regression_reference.mat`. Subsequent refactors can be checked with:

```matlab
stats = compareRegressionReference;
```

The reference deliberately requires the fast `harbut.internal.beamformingCpp`
MEX. This avoids freezing whichever path happened to be available on a
particular machine. Build it with `harbut.buildMex`.
