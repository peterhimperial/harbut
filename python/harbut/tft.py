from __future__ import annotations

import numpy as np

from .beamforming import (
    _resample_background,
    _validate_grid,
    _validate_points,
)
from .regularisation import first_derivative, second_derivative, total_variation


def _sample_travel_times(travel_times, gx, gy, receivers):
    """Bilinearly sample x-first, source-last travel-time fields."""
    times = np.asarray(travel_times, dtype=float)
    receivers = np.asarray(receivers, dtype=float)
    if times.ndim != 3:
        raise ValueError("travel_times must have shape (nx, ny, n_sources)")
    if times.shape[:2] != (gx.size, gy.size):
        raise ValueError("travel-time spatial dimensions must match gx and gy")

    x = receivers[:, 0]
    y = receivers[:, 1]
    inside = (
        (x >= gx[0]) & (x <= gx[-1]) &
        (y >= gy[0]) & (y <= gy[-1])
    )

    ix = np.searchsorted(gx, x, side="right") - 1
    iy = np.searchsorted(gy, y, side="right") - 1
    ix = np.clip(ix, 0, gx.size - 2)
    iy = np.clip(iy, 0, gy.size - 2)

    x0 = gx[ix]
    x1 = gx[ix + 1]
    y0 = gy[iy]
    y1 = gy[iy + 1]
    tx = (x - x0) / (x1 - x0)
    ty = (y - y0) / (y1 - y0)

    result = np.empty((receivers.shape[0], times.shape[2]), dtype=float)
    for source in range(times.shape[2]):
        field = times[:, :, source]
        v00 = field[ix, iy]
        v10 = field[ix + 1, iy]
        v01 = field[ix, iy + 1]
        v11 = field[ix + 1, iy + 1]
        values = (
            (1 - tx) * (1 - ty) * v00
            + tx * (1 - ty) * v10
            + (1 - tx) * ty * v01
            + tx * ty * v11
        )
        result[:, source] = np.where(inside, values, np.nan)
    return result


def _regularisation(slowness, dx):
    second_cost, second_gradient = second_derivative(slowness, dx)
    first_cost, first_gradient = first_derivative(slowness, dx)
    tv_cost, tv_gradient = total_variation(slowness)
    return (
        second_cost, second_gradient,
        first_cost, first_gradient,
        tv_cost, tv_gradient,
    )


def tft_reconstruct(
    t_mat,
    c0,
    sources,
    receivers,
    gx,
    gy,
    n_iterations,
    gradient_scale,
    tv_weight=0.0,
    first_weight=0.0,
    second_weight=0.0,
    *,
    background_velocity=None,
    background_gx=None,
    background_gy=None,
    eikonal_order=2,
):
    """Perform bent-ray time-of-flight tomography.

    Parameters follow MATLAB ``tftReconstruct``. ``t_mat`` is the measured
    travel-time perturbation relative to the homogeneous ``c0`` field and has
    shape ``(n_receivers, n_sources)``. Spatial fields are x-first and points
    have shape ``(n, 2)`` with rows ``[x, y]``.

    An optional initial background is used only to initialise the TFT
    inversion. HARBUT remains a separate stage; this function does not pass
    its output to diffraction tomography automatically.
    """
    if not np.isfinite(c0) or c0 <= 0:
        raise ValueError("c0 must be finite and positive")
    if int(n_iterations) != n_iterations or n_iterations < 0:
        raise ValueError("n_iterations must be a non-negative integer")
    if not np.isfinite(gradient_scale):
        raise ValueError("gradient_scale must be finite")
    for value, name in (
        (tv_weight, "tv_weight"),
        (first_weight, "first_weight"),
        (second_weight, "second_weight"),
    ):
        if not np.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be finite and non-negative")
    if eikonal_order not in (1, 2):
        raise ValueError("eikonal_order must be 1 or 2")

    sources = _validate_points(sources, "sources")
    receivers = _validate_points(receivers, "receivers")
    gx, gy, dx = _validate_grid(gx, gy)
    t_mat = np.asarray(t_mat, dtype=float)
    if t_mat.shape != (receivers.shape[0], sources.shape[0]):
        raise ValueError("t_mat must have shape (n_receivers, n_sources)")

    if background_velocity is None:
        if background_gx is not None or background_gy is not None:
            raise ValueError(
                "background_velocity is required when background grids are supplied"
            )
    elif background_gx is None or background_gy is None:
        raise ValueError(
            "background_gx and background_gy are required with background_velocity"
        )

    try:
        import eikonal_solver as es
    except ImportError as exc:
        raise ImportError(
            "TFT requires the separate eikonal_solver Python package"
        ) from exc

    centre = np.array([np.mean(gx), np.mean(gy)], dtype=float)
    ds = 0.5 * dx
    reference_slowness = np.full((gx.size, gy.size), 1.0 / c0, dtype=float)
    incident_times = es.solve(
        reference_slowness, dx, centre, sources, order=eikonal_order
    )
    incident_samples = _sample_travel_times(
        incident_times, gx, gy, receivers
    )

    if background_velocity is None:
        slowness = reference_slowness.copy()
        travel_times = incident_times
        residual = t_mat.copy()
    else:
        velocity = _resample_background(
            background_velocity, background_gx, background_gy,
            gx, gy, c0,
        )
        slowness = 1.0 / velocity
        travel_times = es.solve(
            slowness, dx, centre, sources, order=eikonal_order
        )
        predicted = _sample_travel_times(
            travel_times, gx, gy, receivers
        ) - incident_samples
        residual = t_mat - predicted

    (
        second_cost, second_gradient,
        first_cost, first_gradient,
        tv_cost, tv_gradient,
    ) = _regularisation(slowness, dx)

    residual = np.where(np.isfinite(residual), residual, 0.0)
    cost = (
        float(np.sum(residual**2))
        + second_cost * second_weight
        + first_cost * first_weight
        + tv_cost * tv_weight
    )
    gradient = es.project_rays(
        travel_times, dx, centre, sources, receivers,
        -residual, ds,
    )
    gradient = (
        gradient
        + second_gradient * second_weight
        + first_gradient * first_weight
        + tv_gradient * tv_weight
    )

    direction = np.zeros_like(slowness)
    beta = 0.7
    alpha = 0.15
    previous_gradient_norm = None

    for iteration in range(int(n_iterations)):
        gradient_norm = float(np.sum(gradient**2))
        if iteration == 0:
            gamma = 0.0
        else:
            gamma = (0.0 if previous_gradient_norm == 0.0
                     else gradient_norm / previous_gradient_norm)
        previous_gradient_norm = gradient_norm

        direction = -gradient * gradient_scale + gamma * direction
        directional_derivative = float(np.sum(direction * gradient))

        step = 1.0
        accepted = False
        for line_search_count in range(6):
            trial_slowness = slowness + direction * step
            trial_slowness = np.where(
                trial_slowness < 0, 1.0 / c0, trial_slowness
            )

            trial_times = es.solve(
                trial_slowness, dx, centre, sources, order=eikonal_order
            )
            trial_samples = _sample_travel_times(
                trial_times, gx, gy, receivers
            )
            trial_residual = t_mat - (trial_samples - incident_samples)
            trial_residual = np.where(
                np.isfinite(trial_residual), trial_residual, 0.0
            )

            trial_second, _ = second_derivative(trial_slowness, dx)
            trial_first, _ = first_derivative(trial_slowness, dx)
            trial_tv, _ = total_variation(trial_slowness)
            trial_cost = (
                float(np.sum(trial_residual**2))
                + trial_second * second_weight
                + trial_first * first_weight
                + trial_tv * tv_weight
            )

            if trial_cost < cost + alpha * step * directional_derivative:
                accepted = True
                break
            if line_search_count < 5:
                step *= beta

        if accepted:
            cost = trial_cost
            residual = trial_residual
            slowness = trial_slowness
            travel_times = trial_times
        else:
            direction.fill(0.0)

        if iteration == int(n_iterations) - 1:
            break

        _, second_gradient = second_derivative(slowness, dx)
        _, first_gradient = first_derivative(slowness, dx)
        _, tv_gradient = total_variation(slowness)
        gradient = es.project_rays(
            travel_times, dx, centre, sources, receivers,
            -residual, ds,
        )
        gradient = (
            gradient
            + second_gradient * second_weight
            + first_gradient * first_weight
            + tv_gradient * tv_weight
        )

    return 1.0 / slowness
