from __future__ import annotations

from .beamforming import beamform
from .diffraction import bf_to_dt


def reconstruct(k_mat, freq, c0, sources, receivers, gx, gy, k_limits, *,
                background_velocity=None, background_gx=None, background_gy=None,
                eikonal_order=2):
    """Run the HARBUT beamforming and diffraction-tomography stages."""
    beamformed = beamform(
        k_mat, freq, c0, sources, receivers, gx, gy,
        background_velocity=background_velocity,
        background_gx=background_gx,
        background_gy=background_gy,
        eikonal_order=eikonal_order)
    velocity, object_function = bf_to_dt(
        beamformed, gx, gy, c0, freq, k_limits,
        background_velocity=background_velocity,
        background_gx=background_gx,
        background_gy=background_gy)
    return velocity, object_function, beamformed
