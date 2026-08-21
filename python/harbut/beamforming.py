from __future__ import annotations

import numpy as np

from ._eikonal import require_eikonal


def _validate_grid(gx, gy):
    gx = np.asarray(gx, dtype=float).reshape(-1)
    gy = np.asarray(gy, dtype=float).reshape(-1)
    if gx.size < 2 or gy.size < 2 or not np.all(np.isfinite(gx)) or not np.all(np.isfinite(gy)):
        raise ValueError("gx and gy must contain at least two finite coordinates")
    dx_values = np.diff(gx)
    dy_values = np.diff(gy)
    dx = float(dx_values[0])
    dy = float(dy_values[0])
    if dx <= 0 or dy <= 0:
        raise ValueError("gx and gy must be strictly increasing")
    tolerance = 1e-9 * max(dx, dy)
    if (np.max(np.abs(dx_values - dx)) > tolerance or
            np.max(np.abs(dy_values - dy)) > tolerance or
            abs(dx - dy) > tolerance):
        raise ValueError("gx and gy must be uniformly spaced with the same grid spacing")
    return gx, gy, dx


def _validate_points(points, name):
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or points.shape[0] == 0:
        raise ValueError(f"{name} must have shape (n, 2)")
    if not np.all(np.isfinite(points)):
        raise ValueError(f"{name} must contain finite real coordinates")
    return np.ascontiguousarray(points)


def _validate_array_geometry(points, name):
    if points.shape[0] < 3:
        raise ValueError(f"{name} must contain at least three transducers")
    if np.unique(points, axis=0).shape[0] != points.shape[0]:
        raise ValueError(f"{name} coordinates must be distinct")


def _sort_array(points, centre):
    relative = ((points[:, 0] - centre[0]) +
                1j * (points[:, 1] - centre[1]))
    angles = np.angle(relative / relative[0])
    if np.all(np.diff(angles) >= 0):
        return points, np.arange(points.shape[0])
    order = np.argsort(angles, kind="stable")
    return points[order], order


def _validate_background(background_velocity, background_gx, background_gy):
    bg = np.asarray(background_velocity, dtype=float)
    bg_gx = np.asarray(background_gx, dtype=float).reshape(-1)
    bg_gy = np.asarray(background_gy, dtype=float).reshape(-1)
    if bg.shape != (bg_gx.size, bg_gy.size):
        raise ValueError("background_velocity must have shape (len(background_gx), len(background_gy))")
    if (bg_gx.size < 2 or bg_gy.size < 2 or
            not np.all(np.isfinite(bg_gx)) or not np.all(np.isfinite(bg_gy)) or
            not np.all(np.diff(bg_gx) > 0) or not np.all(np.diff(bg_gy) > 0)):
        raise ValueError("background grids must be finite and strictly increasing")
    if not np.all(np.isfinite(bg)) or np.any(bg <= 0):
        raise ValueError("background_velocity must contain finite positive values")
    return bg, bg_gx, bg_gy


def _resample_background(background_velocity, background_gx, background_gy,
                         gx, gy, c0):
    bg, bg_gx, bg_gy = _validate_background(
        background_velocity, background_gx, background_gy)
    x, y = np.meshgrid(gx, gy, indexing="ij")
    inside = ((x >= bg_gx[0]) & (x <= bg_gx[-1]) &
              (y >= bg_gy[0]) & (y <= bg_gy[-1]))

    ix = np.searchsorted(bg_gx, x, side="right") - 1
    iy = np.searchsorted(bg_gy, y, side="right") - 1
    ix = np.clip(ix, 0, bg_gx.size - 2)
    iy = np.clip(iy, 0, bg_gy.size - 2)

    x0 = bg_gx[ix]
    x1 = bg_gx[ix + 1]
    y0 = bg_gy[iy]
    y1 = bg_gy[iy + 1]
    tx = (x - x0) / (x1 - x0)
    ty = (y - y0) / (y1 - y0)

    v00 = bg[ix, iy]
    v10 = bg[ix + 1, iy]
    v01 = bg[ix, iy + 1]
    v11 = bg[ix + 1, iy + 1]
    result = ((1 - tx) * (1 - ty) * v00 +
              tx * (1 - ty) * v10 +
              (1 - tx) * ty * v01 +
              tx * ty * v11)
    return np.where(inside, result, c0)


def beamform(k_mat, freq, c0, sources, receivers, gx, gy, *,
             background_velocity=None, background_gx=None, background_gy=None,
             eikonal_order=2, beam_values=None, dtheta=0.0):
    """Beamform a receiver-first/source-second scattering matrix.

    Spatial fields are x-first. ``sources`` and ``receivers`` have shape
    ``(n, 2)`` with rows ``[x, y]``. If a background is supplied, it is used
    only for propagation correction; it is not inferred from TFT.
    """
    if not np.isfinite(freq) or freq <= 0 or not np.isfinite(c0) or c0 <= 0:
        raise ValueError("freq and c0 must be finite and positive")

    sources = _validate_points(sources, "sources")
    receivers = _validate_points(receivers, "receivers")
    _validate_array_geometry(sources, "sources")
    _validate_array_geometry(receivers, "receivers")
    k_mat = np.asarray(k_mat)
    if k_mat.shape != (receivers.shape[0], sources.shape[0]):
        raise ValueError("k_mat must have shape (n_receivers, n_sources)")

    gx, gy, dx = _validate_grid(gx, gy)
    centre = np.array([np.mean(gx), np.mean(gy)])
    sources, source_order = _sort_array(sources, centre)
    receivers, receiver_order = _sort_array(receivers, centre)
    k_mat = np.asarray(k_mat[np.ix_(receiver_order, source_order)], dtype=np.complex128)
    k_mat = np.where(np.isfinite(k_mat), k_mat, 0.0)

    kwargs = {}
    if beam_values is not None:
        beam_values = np.asarray(beam_values, dtype=np.complex128)
        if beam_values.ndim != 1 or beam_values.size == 0:
            raise ValueError("beam_values must be a non-empty one-dimensional array")
        if not np.all(np.isfinite(beam_values)):
            raise ValueError("beam_values must contain finite values")
        if not np.isfinite(dtheta) or dtheta <= 0:
            raise ValueError("dtheta must be finite and positive when beam_values is supplied")
        kwargs["beam_values"] = beam_values
        kwargs["dtheta"] = float(dtheta)

    if background_velocity is not None:
        if background_gx is None or background_gy is None:
            raise ValueError("background_gx and background_gy are required with background_velocity")
        background = _resample_background(
            background_velocity, background_gx, background_gy, gx, gy, c0)
        es = require_eikonal("Background-corrected beamforming")

        slowness = 1.0 / background
        reference_slowness = np.full(background.shape, 1.0 / c0)
        source_times = es.solve(slowness, dx, centre, sources, order=eikonal_order)
        source_reference = es.solve(
            reference_slowness, dx, centre, sources, order=eikonal_order)
        source_distortion = source_times - source_reference

        if np.array_equal(sources, receivers):
            receiver_distortion = source_distortion
        else:
            receiver_times = es.solve(slowness, dx, centre, receivers, order=eikonal_order)
            receiver_reference = es.solve(
                reference_slowness, dx, centre, receivers, order=eikonal_order)
            receiver_distortion = receiver_times - receiver_reference

        kwargs["source_distortion"] = np.asarray(source_distortion, dtype=float)
        kwargs["receiver_distortion"] = np.asarray(receiver_distortion, dtype=float)
    elif background_gx is not None or background_gy is not None:
        raise ValueError("background_velocity is required when background grids are supplied")

    from . import _beamforming

    return _beamforming.beamform(
        k_mat, float(freq), float(c0), sources, receivers,
        gx.size, gy.size, dx, centre[0], centre[1], **kwargs)
