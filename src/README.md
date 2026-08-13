# Shared beamforming core

`beamformingCore.cpp` is the numerical beamforming implementation used by both
MATLAB and Python.

The public C++ interface deliberately has one execution function:

```cpp
harbut::beamforming::beamform(image, problem);
```

`Problem` contains the reconstruction grid, source and receiver coordinate
views, receiver-first/source-second scattering matrix, frequency/reference
velocity, optional propagation-distortion fields and an optional directional
beam pattern.

The core detects colocated source/receiver arrays using the historical
`1e-4 * wavelength` coordinate tolerance. It then reuses one steering field for
the colocated case or constructs separate source and receiver steering fields
for a general array. Distortion fields select the background-corrected steering
calculation without changing the public entry point.

## Storage

The language gateways convert data to the following layouts before calling the
core:

- output image: `x + nx*y`;
- distortion field: `x + nx*(y + ny*transducer)`;
- scattering matrix: `receiver + nReceivers*source`.

These correspond to the package-level x-first spatial convention and
receiver-first/source-second measurement convention.

## Numerical regression

`tests/cpp/testBeamformingCore.cpp` directly exercises all four combinations of
general/colocated and homogeneous/distorted beamforming. It also covers the
directional-beam branch and distortion validation. Run it on Linux with:

```bash
tests/cpp/run.sh
```

The MATLAB and Python test suites provide the higher-level frozen-reference
checks for the two gateways.
