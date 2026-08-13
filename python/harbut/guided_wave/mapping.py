"""Explicit velocity/thickness mappings for guided-wave tomography."""

from __future__ import annotations

import numpy as np

from .dispersion import velocities


def _thickness_from_velocity(
    target_velocity,
    frequency,
    mode,
    thickness_bounds,
    *,
    velocity_kind,
    E=None,
    nu=None,
    rho=None,
    cl=None,
    cs=None,
    n_samples=201,
    clip=False,
):
    """Invert one velocity component over an explicitly bounded branch."""
    if velocity_kind not in {"phase", "group"}:
        raise ValueError("velocity_kind must be 'phase' or 'group'")

    velocity_label = f"{velocity_kind} velocity"
    argument_name = f"{velocity_kind}_velocity"
    target = np.asarray(target_velocity, dtype=float)
    if np.any(np.isinf(target)):
        raise ValueError(f"{argument_name} must not contain infinities")
    if not np.isscalar(frequency) or not np.isfinite(frequency) or frequency <= 0:
        raise ValueError("frequency must be a positive finite scalar")
    bounds = np.asarray(thickness_bounds, dtype=float).reshape(-1)
    if bounds.size != 2 or np.any(~np.isfinite(bounds)) or not (0 < bounds[0] < bounds[1]):
        raise ValueError("thickness_bounds must be [minimum, maximum] with 0 < minimum < maximum")
    if not isinstance(n_samples, (int, np.integer)) or n_samples < 20:
        raise ValueError("n_samples must be an integer >= 20")

    thickness_curve = np.linspace(bounds[0], bounds[1], int(n_samples))
    phase_curve, group_curve = velocities(
        float(frequency),
        thickness_curve,
        mode,
        E=E,
        nu=nu,
        rho=rho,
        cl=cl,
        cs=cs,
    )
    velocity_curve = phase_curve if velocity_kind == "phase" else group_curve

    valid = np.isfinite(velocity_curve)
    if np.count_nonzero(valid) < 2:
        raise ValueError("the selected mode does not propagate across enough of thickness_bounds")
    thickness_curve = thickness_curve[valid]
    velocity_curve = velocity_curve[valid]

    differences = np.diff(velocity_curve)
    tolerance = 1e-9 * max(1.0, float(np.max(np.abs(velocity_curve))))
    increasing = np.all(differences >= -tolerance)
    decreasing = np.all(differences <= tolerance)
    if not (increasing or decreasing):
        raise ValueError(
            f"{velocity_label} is not monotonic across thickness_bounds; "
            "narrow the bounds to select one branch"
        )
    if np.ptp(velocity_curve) <= tolerance:
        raise ValueError(f"{velocity_label} is effectively constant across thickness_bounds")

    if decreasing:
        velocity_curve = velocity_curve[::-1]
        thickness_curve = thickness_curve[::-1]

    flat_target = target.reshape(-1)
    if clip:
        query = np.clip(flat_target, velocity_curve[0], velocity_curve[-1])
        result = np.interp(query, velocity_curve, thickness_curve)
    else:
        result = np.interp(
            flat_target,
            velocity_curve,
            thickness_curve,
            left=np.nan,
            right=np.nan,
        )
    result[np.isnan(flat_target)] = np.nan
    result = result.reshape(target.shape)
    if result.ndim == 0:
        return float(result)
    return result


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
    return _thickness_from_velocity(
        group_velocity,
        frequency,
        mode,
        thickness_bounds,
        velocity_kind="group",
        E=E,
        nu=nu,
        rho=rho,
        cl=cl,
        cs=cs,
        n_samples=n_samples,
        clip=clip,
    )


def thickness_from_phase_velocity(
    phase_velocity,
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
    """Invert phase velocity to thickness over an explicitly bounded branch.

    The phase-velocity curve must be monotonic over ``thickness_bounds``.
    Narrow the bounds if the selected mode is non-monotonic there. Values
    outside the tabulated phase-velocity range return NaN unless ``clip=True``.
    """
    return _thickness_from_velocity(
        phase_velocity,
        frequency,
        mode,
        thickness_bounds,
        velocity_kind="phase",
        E=E,
        nu=nu,
        rho=rho,
        cl=cl,
        cs=cs,
        n_samples=n_samples,
        clip=clip,
    )
