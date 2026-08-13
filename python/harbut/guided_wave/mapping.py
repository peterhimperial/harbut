"""Explicit velocity/thickness mappings for guided-wave HARBUT backgrounds."""

from __future__ import annotations

import numpy as np

from .dispersion import velocities


def thickness_from_group_velocity(
    group_velocity,
    frequency,
    mode,
    thickness_bounds,
    *,
    E=None,
    nu=None,
    rho=None,
    cl=None,
    cs=None,
    n_samples=201,
    clip=False,
):
    """Invert group velocity to thickness over an explicitly bounded branch.

    The group-velocity curve must be monotonic over ``thickness_bounds``.
    Narrow the bounds if the selected mode is non-monotonic there. Values
    outside the tabulated group-velocity range return NaN unless ``clip=True``.
    """
    target = np.asarray(group_velocity, dtype=float)
    if np.any(~np.isfinite(target)):
        # Preserve NaNs in imaging fields, but reject infinities.
        if np.any(np.isinf(target)):
            raise ValueError("group_velocity must not contain infinities")
    if not np.isscalar(frequency) or not np.isfinite(frequency) or frequency <= 0:
        raise ValueError("frequency must be a positive finite scalar")
    bounds = np.asarray(thickness_bounds, dtype=float).reshape(-1)
    if bounds.size != 2 or np.any(~np.isfinite(bounds)) or not (0 < bounds[0] < bounds[1]):
        raise ValueError("thickness_bounds must be [minimum, maximum] with 0 < minimum < maximum")
    if not isinstance(n_samples, (int, np.integer)) or n_samples < 20:
        raise ValueError("n_samples must be an integer >= 20")

    thickness_curve = np.linspace(bounds[0], bounds[1], int(n_samples))
    _, group_curve = velocities(
        float(frequency),
        thickness_curve,
        mode,
        E=E,
        nu=nu,
        rho=rho,
        cl=cl,
        cs=cs,
    )
    valid = np.isfinite(group_curve)
    if np.count_nonzero(valid) < 2:
        raise ValueError("the selected mode does not propagate across enough of thickness_bounds")
    thickness_curve = thickness_curve[valid]
    group_curve = group_curve[valid]

    differences = np.diff(group_curve)
    tolerance = 1e-9 * max(1.0, float(np.max(np.abs(group_curve))))
    increasing = np.all(differences >= -tolerance)
    decreasing = np.all(differences <= tolerance)
    if not (increasing or decreasing):
        raise ValueError(
            "group velocity is not monotonic across thickness_bounds; narrow the bounds to select one branch"
        )
    if np.ptp(group_curve) <= tolerance:
        raise ValueError("group velocity is effectively constant across thickness_bounds")

    if decreasing:
        group_curve = group_curve[::-1]
        thickness_curve = thickness_curve[::-1]

    flat_target = target.reshape(-1)
    if clip:
        query = np.clip(flat_target, group_curve[0], group_curve[-1])
        result = np.interp(query, group_curve, thickness_curve)
    else:
        result = np.interp(flat_target, group_curve, thickness_curve, left=np.nan, right=np.nan)
    result[np.isnan(flat_target)] = np.nan
    result = result.reshape(target.shape)
    if result.ndim == 0:
        return float(result)
    return result
