"""Minimal maintained HARBUT API example.

The deterministic scattering matrix is an API/software fixture rather than a
physical scattering benchmark. No eikonal solver is needed for this homogeneous
example.
"""

from __future__ import annotations

import numpy as np

import harbut


def main():
    c0 = 1500.0
    freq = 150e3
    dx = 1e-3
    gx = np.arange(-14, 15, dtype=float) * dx
    gy = np.arange(-14, 15, dtype=float) * dx

    n_src = 12
    n_rec = 14
    radius = 12e-3
    alpha_src = np.arange(n_src) / n_src * 2*np.pi
    alpha_rec = (np.arange(n_rec) + 0.37) / n_rec * 2*np.pi
    sources = radius * np.column_stack((np.cos(alpha_src), np.sin(alpha_src)))
    receivers = radius * np.column_stack((np.cos(alpha_rec), np.sin(alpha_rec)))

    r_index, s_index = np.meshgrid(
        np.arange(1, n_rec + 1), np.arange(1, n_src + 1), indexing="ij"
    )
    amplitude = 1e-4 * (1 + 0.1*np.cos(0.31*r_index - 0.23*s_index))
    phase = 0.17*r_index + 0.11*s_index + 0.013*r_index*s_index
    k_mat = amplitude * np.exp(1j*phase)

    velocity, object_function, beamformed = harbut.reconstruct(
        k_mat,
        freq,
        c0,
        sources,
        receivers,
        gx,
        gy,
        [0.25, 0.35, 1.65, 1.85],
    )

    print("beamformed shape:", beamformed.shape)
    print("object shape:    ", object_function.shape)
    print("velocity range:  ", float(np.min(velocity)), float(np.max(velocity)))
    return velocity, object_function, beamformed


if __name__ == "__main__":
    main()
