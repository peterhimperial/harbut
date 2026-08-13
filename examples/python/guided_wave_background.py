"""Map an A0 group-velocity field to thickness and HARBUT phase velocity."""

from __future__ import annotations

import numpy as np

from harbut import guided_wave as gw


def main():
    material = dict(E=70e9, nu=0.33, rho=2700.0)
    frequency = 50e3

    x = np.linspace(-20e-3, 20e-3, 41)
    y = np.linspace(-20e-3, 20e-3, 41)
    X, Y = np.meshgrid(x, y, indexing="ij")
    true_thickness = 10e-3 - 2e-3 * np.exp(-((X / 7e-3) ** 2 + (Y / 7e-3) ** 2))

    _, measured_group_velocity = gw.velocities(
        frequency, true_thickness, "A0", **material
    )
    recovered_thickness = gw.thickness_from_group_velocity(
        measured_group_velocity,
        frequency,
        "A0",
        [7e-3, 11e-3],
        **material,
    )
    harbut_phase_velocity, _ = gw.velocities(
        frequency, recovered_thickness, "A0", **material
    )

    print("thickness range (mm):", 1e3*np.nanmin(recovered_thickness),
          1e3*np.nanmax(recovered_thickness))
    print("A0 phase-velocity range (m/s):", np.nanmin(harbut_phase_velocity),
          np.nanmax(harbut_phase_velocity))
    print("max thickness round-trip error (um):",
          1e6*np.nanmax(np.abs(recovered_thickness-true_thickness)))
    return recovered_thickness, harbut_phase_velocity


if __name__ == "__main__":
    main()
