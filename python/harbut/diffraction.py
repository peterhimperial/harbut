from __future__ import annotations

import numpy as np

from .beamforming import _resample_background, _validate_grid


def _validate_k_limits(k_limits):
    values = np.asarray(k_limits, dtype=float).reshape(-1)
    if values.size not in (2, 4) or not np.all(np.isfinite(values)):
        raise ValueError("k_limits must contain two or four finite values")
    if np.any(values < 0) or values[0] >= values[1]:
        raise ValueError("k_limits must be ordered and non-negative")
    if values.size == 4 and (values[2] >= values[3] or values[1] > values[2]):
        raise ValueError("four k_limits must satisfy k1 < k2 <= k3 < k4")
    return values


def _fft_wavenumbers(n, dk):
    half_n = int(np.floor(n / 2 + 0.5))
    values = np.arange(n, dtype=float) * dk
    if half_n < n:
        values[half_n:] = -np.arange(n - half_n, 0, -1, dtype=float) * dk
    return values


def _cosine_low_pass(values, taper_start, taper_end):
    window = 0.5 * (1 + np.cos(
        np.pi * (values - taper_start) / (taper_end - taper_start)))
    window = np.where(values < taper_start, 1.0, window)
    window = np.where(values >= taper_end, 0.0, window)
    return window


def _radial_window(normalised_kr, k_limits):
    if k_limits.size == 2:
        return _cosine_low_pass(normalised_kr, k_limits[0], k_limits[1])
    low_pass = _cosine_low_pass(normalised_kr, k_limits[2], k_limits[3])
    high_pass = 1 - _cosine_low_pass(normalised_kr, k_limits[0], k_limits[1])
    return low_pass * high_pass


def bf_to_dt(beamformed, gx, gy, c0, freq, k_limits, *,
             background_velocity=None, background_gx=None, background_gy=None):
    """Apply the historical HARBUT Fourier-diffraction filter."""
    if not np.isfinite(c0) or c0 <= 0 or not np.isfinite(freq) or freq <= 0:
        raise ValueError("c0 and freq must be finite and positive")

    gx, gy, dx = _validate_grid(gx, gy)
    beamformed = np.asarray(beamformed, dtype=np.complex128)
    if beamformed.shape != (gx.size, gy.size):
        raise ValueError("beamformed must have shape (len(gx), len(gy))")
    beamformed = np.where(np.isfinite(beamformed), beamformed, 0.0)
    k_limits = _validate_k_limits(k_limits)

    dkx = 2*np.pi / (dx * gx.size)
    dky = 2*np.pi / (dx * gy.size)
    kx = _fft_wavenumbers(gx.size, dkx)
    ky = _fft_wavenumbers(gy.size, dky)
    kx_grid, ky_grid = np.meshgrid(kx, ky, indexing="ij")
    kr = np.sqrt(kx_grid**2 + ky_grid**2)
    k0 = 2*np.pi*freq/c0
    radial_window = _radial_window(kr/k0, k_limits)

    with np.errstate(invalid="ignore"):
        filter_values = (-k0 * kr * np.sqrt(1 - (kr/(2*k0))**2) /
                         (8*np.pi**2))
    filter_values = np.where(np.isfinite(filter_values), filter_values, 0.0)

    dkr = np.sqrt(dkx**2 + dky**2)
    kr1 = 0.2 * dkr
    filter_values[0, 0] = (
        -k0 * kr1 * np.sqrt(1 - (kr1/(2*k0))**2) / (8*np.pi**2))

    filtered = np.fft.fft2(beamformed) * filter_values * radial_window
    filtered = np.where(np.isfinite(filtered), filtered, 0.0)
    object_function = np.fft.ifft2(filtered)

    if background_velocity is None:
        if background_gx is not None or background_gy is not None:
            raise ValueError("background_velocity is required when background grids are supplied")
        background_object = 0.0
    else:
        if background_gx is None or background_gy is None:
            raise ValueError("background_gx and background_gy are required with background_velocity")
        background = _resample_background(
            background_velocity, background_gx, background_gy, gx, gy, c0)
        background_object = k0**2 * ((c0/background)**2 - 1)

    argument = np.real(object_function + background_object) / k0**2 + 1
    with np.errstate(divide="ignore", invalid="ignore"):
        velocity = c0 / np.real(np.sqrt(argument.astype(np.complex128)))
    return velocity, object_function
