# Numerical conventions

## Coordinates and array layout

HARBUT uses **x-first** spatial arrays in both MATLAB and Python:

- a 2-D field has shape `(nx, ny)`;
- a source/receiver array has shape `(n, 2)` with rows `[x, y]`;
- an eikonal travel-time field has shape `(nx, ny, nSources)`;
- measured matrices are receiver-first/source-second, i.e.
  `(nReceivers, nSources)`.

MATLAB's `interp2` uses its conventional row/column interface, so transposes or
argument swaps at an interpolation boundary are implementation details only;
they do not change the package-level x-first convention.

## Reconstruction grid

The maintained beamformer and BF-to-DT filter use one spatial increment for x
and y. `gx` and `gy` must therefore be strictly increasing, uniformly spaced
and have the same spacing. Rectangular numbers of x and y samples are allowed.

## Source and receiver ordering

The beamformer estimates each transducer tangent from neighbouring elements.
Source and receiver coordinates may be supplied in any cyclic ordering around
the reconstruction region; the wrappers sort the coordinates and permute the
corresponding rows/columns of the data matrix consistently before entering the
C++ core.

## Background models

TFT and HARBUT are separate stages.

A HARBUT background is supplied explicitly and is used in two places:

1. to calculate propagation/distortion corrections for beamforming;
2. to add the corresponding background object function during BF-to-DT
   conversion.

The package never automatically feeds a TFT image into HARBUT. This allows a
caller to insert a problem-specific mapping, for example group velocity ->
thickness -> phase velocity for guided waves.

## Beamforming core

MATLAB and Python call the same C++17/Eigen/OpenMP beamforming core. Both
gateways construct one `Problem` data model and call one C++ `beamform` entry
point. The core then selects the appropriate calculation internally for:

- distinct or colocated source/receiver arrays;
- homogeneous propagation or supplied distortion fields.

This keeps overlap detection, distortion requirements, array-tangent geometry
and steering generation in one implementation rather than duplicating them in
each language gateway.

The historical pure-MATLAB circular-array beamformer used a different steering
model and has been removed from the maintained repository. Circular colocated
arrays use the overlap calculation selected inside the shared C++ core.

## BF-to-DT filter

`bfToDt` / `bf_to_dt` apply the historical HARBUT radial Fourier filter. Both
the two-limit low-pass form and four-limit band-pass form are supported. The
historical non-zero replacement at the zero-wavenumber filter sample is
preserved and covered by regression tests.

## TFT objective

The TFT data objective is the sum of squared travel-time residuals plus the
selected regularisation terms. The historical ray projector already contains
the effective factor of two required by this objective through its transverse
cosine/Hann deposition normalisation; no additional factor of two is applied
in the TFT optimiser.

## Guided-wave layer

Guided-wave utilities are optional and do not change the generic HARBUT data
model. Plate `thickness` means full physical thickness. The Lamb-wave solver
uses frequency in Hz and thickness in metres; phase and group velocities are in
m/s.

A TFT group-velocity image is never interpreted automatically as a HARBUT phase-
velocity background. The guided-wave layer provides explicit group velocity ->
thickness and thickness -> phase-velocity calculations so that this physical
model remains visible in research scripts.
