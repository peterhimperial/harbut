"""Generate synthetic travel times and run a short TFT inversion."""

from __future__ import annotations

import numpy as np

import eikonal_solver as es
import harbut


def _sample_travel_times(travel_times, gx, gy, receivers):
    """Bilinear sampling for the synthetic-data step only."""
    x = receivers[:, 0]
    y = receivers[:, 1]
    ix = np.searchsorted(gx, x, side="right") - 1
    iy = np.searchsorted(gy, y, side="right") - 1
    ix = np.clip(ix, 0, gx.size - 2)
    iy = np.clip(iy, 0, gy.size - 2)

    tx = (x - gx[ix]) / (gx[ix + 1] - gx[ix])
    ty = (y - gy[iy]) / (gy[iy + 1] - gy[iy])
    result = np.empty((receivers.shape[0], travel_times.shape[2]))
    for source in range(travel_times.shape[2]):
        field = travel_times[:, :, source]
        result[:, source] = (
            (1 - tx)*(1 - ty)*field[ix, iy]
            + tx*(1 - ty)*field[ix + 1, iy]
            + (1 - tx)*ty*field[ix, iy + 1]
            + tx*ty*field[ix + 1, iy + 1]
        )
    return result


def main():
    c0 = 1500.0
    dx = 1.5e-3
    gx = np.arange(-10, 11, dtype=float) * dx
    gy = np.arange(-10, 11, dtype=float) * dx
    x, y = np.meshgrid(gx, gy, indexing="ij")
    true_velocity = c0 + 30*np.exp(
        -((x - 2e-3)**2 + (y + 1e-3)**2) / (5e-3)**2
    )

    n_trans = 12
    radius = 12e-3
    alpha = np.arange(n_trans) / n_trans * 2*np.pi
    points = radius * np.column_stack((np.cos(alpha), np.sin(alpha)))
    centre = np.array([np.mean(gx), np.mean(gy)])

    true_times = es.solve(1/true_velocity, dx, centre, points, order=2)
    reference_times = es.solve(
        np.full(true_velocity.shape, 1/c0), dx, centre, points, order=2
    )
    t_mat = (
        _sample_travel_times(true_times, gx, gy, points)
        - _sample_travel_times(reference_times, gx, gy, points)
    )
    np.fill_diagonal(t_mat, np.nan)

    velocity = harbut.tft_reconstruct(
        t_mat,
        c0,
        points,
        points,
        gx,
        gy,
        n_iterations=3,
        gradient_scale=2.0,
    )

    print("TFT shape:         ", velocity.shape)
    print("TFT velocity range:", float(np.min(velocity)), float(np.max(velocity)))
    return velocity, true_velocity, t_mat


if __name__ == "__main__":
    main()
