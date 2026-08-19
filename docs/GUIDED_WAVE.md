# Guided-wave utilities

The guided-wave code is an **optional domain layer**. The HARBUT beamformer,
BF-to-DT stage and TFT inversion do not depend on it. This keeps the main
reconstruction usable for acoustic or other equivalent-wave problems while
providing the conversions needed for plate guided-wave tomography.

The intended guided-wave mappings are explicit:

```text
TFT / ray tomography                acoustic FWI
   group velocity                   phase velocity
         |                               |
         v                               v
     thickness                        thickness
         |                               |
         v                               v
phase velocity for HARBUT       phase velocity at the next
or another frequency             inversion frequency
```

No HARBUT function performs these conversions automatically.

## Material specification

The preferred material inputs are Young's modulus, Poisson's ratio and density:

```python
from harbut import guided_wave as gw

cp, cg = gw.velocities(
    50e3, 10e-3, "A0",
    E=70e9, nu=0.33, rho=2700,
)
```

The corresponding MATLAB call is:

```matlab
[cp, cg] = harbut.guidedWave.velocities(50e3, 10e-3, 'A0', ...
    'E', 70e9, 'nu', 0.33, 'rho', 2700);
```

Bulk longitudinal and shear-wave speeds may be supplied instead:

```python
cp, cg = gw.velocities(
    50e3, 10e-3, "A0",
    cl=6300, cs=3100, rho=2700,
)
```

The conversion helpers are also public:

```python
cl, cs = gw.elastic_wave_speeds(E=70e9, nu=0.33, rho=2700)
E, nu = gw.elastic_constants(cl=cl, cs=cs, rho=2700)
```

MATLAB equivalents are `harbut.guidedWave.elasticWaveSpeeds` and
`harbut.guidedWave.elasticConstants`.

## Supported modes

The lightweight isotropic-plate solver currently supports:

- `A0`;
- `S0`;
- `SH0`, `SH1`, `SH2`, ... .

A0 and S0 are found from the Rayleigh-Lamb characteristic equations for a
homogeneous isotropic traction-free plate. The implementation uses full plate
thickness and exploits the frequency-thickness scaling of those equations.
Group velocity is obtained by differentiating the solved phase-velocity curve
with respect to frequency-thickness.

SH modes are analytic. `SH0` is non-dispersive with `cp = cg = cs`; higher SH
modes return `NaN` below their cutoff.

Higher-order Lamb modes are deliberately **not** tracked yet. If the research
requires A1/S1 or mode crossing/zero-group-velocity behaviour, that should be
added as a separate numerical extension rather than silently inferred by the
A0/S0 root finder.

The Rayleigh-Lamb equations used here are the standard isotropic-plate form,
for example as written in Pant et al., *Composite Structures* 111 (2014),
566-579: https://doi.org/10.1016/j.compstruct.2014.01.034

## Velocity to thickness

Both phase and group velocity can be inverted to thickness over an explicitly
bounded branch. The forward curves always come from `velocities(...)`; there is
no separate inverse dispersion model.

Group velocity, for example after TFT/ray tomography:

```python
thickness = gw.thickness_from_group_velocity(
    group_velocity,
    50e3,
    "A0",
    [7e-3, 13e-3],
    E=70e9, nu=0.33, rho=2700,
)
phase_velocity, _ = gw.velocities(
    50e3, thickness, "A0",
    E=70e9, nu=0.33, rho=2700,
)
```

Phase velocity, for example after an acoustic FWI reconstruction:

```python
thickness = gw.thickness_from_phase_velocity(
    phase_velocity,
    50e3,
    "A0",
    [7e-3, 13e-3],
    E=70e9, nu=0.33, rho=2700,
)
next_phase_velocity, _ = gw.velocities(
    75e3, thickness, "A0",
    E=70e9, nu=0.33, rho=2700,
)
```

MATLAB provides the corresponding calls:

```matlab
thicknessFromGroup = harbut.guidedWave.thicknessFromGroupVelocity( ...
    groupVelocity, 50e3, 'A0', [7e-3 13e-3], ...
    'E', 70e9, 'nu', 0.33, 'rho', 2700);
thicknessFromPhase = harbut.guidedWave.thicknessFromPhaseVelocity( ...
    phaseVelocity, 50e3, 'A0', [7e-3 13e-3], ...
    'E', 70e9, 'nu', 0.33, 'rho', 2700);
```

The supplied thickness interval must select a monotonic part of the chosen
velocity curve. This is intentional: an inverse is ambiguous where the selected
phase- or group-velocity curve is non-monotonic. The mapping raises an error and
the caller must narrow the physical thickness range. A velocity curve that is
effectively constant over the interval is also rejected.

Scalar or array velocity inputs are accepted and the input shape is preserved.
NaNs are preserved. Values outside the tabulated velocity range return `NaN` by
default. `clip=True` in Python or `'clip', true` in MATLAB can be used when
clipping explicitly to the selected thickness bounds is wanted.

## Scope

These utilities assume a homogeneous, isotropic, traction-free plate. They do
not include anisotropy, fluid loading, attenuation, mode conversion or a Pogo-
specific data model. Those are research-workflow concerns and can be layered on
top without changing the generic HARBUT reconstruction.
