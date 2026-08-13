# Examples

The examples in `matlab/` and `python/` use the maintained public interfaces.

## MATLAB

- `harbutCylinderExample.m` is the principal physical HARBUT example. It
  generates analytic scattering data for a fluid cylinder in a circular array,
  reconstructs a bent-ray TFT background, and then performs background-corrected
  HARBUT.
- `cylCircArray.m` is the fast analytic cylinder data generator used by that
  example. It exploits a centred cylinder and circular-array symmetry.
- `cylArbArray.m` is the corresponding analytic generator for arbitrary source
  and receiver positions or an off-centre cylinder.
- `harbutQuickStart.m` is a deliberately small deterministic API example that
  does not require `eikonal_solver`.
- `tftQuickStart.m` is a small standalone TFT example.
- `guidedWaveBackgroundExample.m` demonstrates both A0 group-velocity ->
  thickness -> phase-velocity mapping for HARBUT and phase-velocity -> thickness
  mapping for an FWI-style result.

The cylinder and TFT examples require the separate `eikonal_solver` MATLAB
package on the path. The beamforming MEX must also have been built.

## Python

- `harbut_quick_start.py` demonstrates homogeneous HARBUT.
- `tft_quick_start.py` demonstrates TFT and requires `eikonal_solver`.
- `guided_wave_background.py` demonstrates the same group- and phase-velocity
  thickness mappings in Python.

The Python examples are intentionally small API examples; the analytic cylinder
forward model is currently retained in MATLAB, where the original validated
implementation exists.
