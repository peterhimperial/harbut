import numpy as np
import pytest

from harbut import guided_wave as gw


MATERIAL = dict(E=200e9, nu=0.3, rho=7800.0)


def test_elastic_material_round_trip():
    cl, cs = gw.elastic_wave_speeds(**MATERIAL)
    E, nu = gw.elastic_constants(cl=cl, cs=cs, rho=MATERIAL["rho"])
    np.testing.assert_allclose(E, MATERIAL["E"], rtol=2e-15)
    np.testing.assert_allclose(nu, MATERIAL["nu"], rtol=2e-15)

    cl2, cs2 = gw.elastic_wave_speeds(cl=cl, cs=cs, rho=MATERIAL["rho"])
    assert cl2 == cl
    assert cs2 == cs

    cp_moduli, cg_moduli = gw.velocities(50e3, 10e-3, "A0", **MATERIAL)
    cp_speeds, cg_speeds = gw.velocities(
        50e3, 10e-3, "A0", cl=cl, cs=cs, rho=MATERIAL["rho"]
    )
    np.testing.assert_allclose([cp_speeds, cg_speeds], [cp_moduli, cg_moduli], rtol=0, atol=1e-12)


def test_a0_s0_reference_values():
    cp_a0, cg_a0 = gw.velocities(50e3, 10e-3, "A0", **MATERIAL)
    cp_s0, cg_s0 = gw.velocities(50e3, 10e-3, "S0", **MATERIAL)

    np.testing.assert_allclose(cp_a0, 1867.63461814669, rtol=0, atol=2e-8)
    np.testing.assert_allclose(cg_a0, 2901.69409393, rtol=0, atol=2e-5)
    np.testing.assert_allclose(cp_s0, 5293.45118841282, rtol=0, atol=2e-8)
    np.testing.assert_allclose(cg_s0, 5263.06474929, rtol=0, atol=2e-5)


def test_low_frequency_lamb_limits():
    E = MATERIAL["E"]
    nu = MATERIAL["nu"]
    rho = MATERIAL["rho"]
    extensional = np.sqrt(E / (rho * (1 - nu**2)))

    cp_s0, cg_s0 = gw.velocities(100.0, 10e-3, "S0", **MATERIAL)
    cp_a0, cg_a0 = gw.velocities(100.0, 10e-3, "A0", **MATERIAL)

    np.testing.assert_allclose(cp_s0, extensional, rtol=1e-7)
    np.testing.assert_allclose(cg_s0, extensional, rtol=1e-7)
    np.testing.assert_allclose(cg_a0, 2 * cp_a0, rtol=8e-4)


def test_sh_modes_and_cutoff():
    _, cs = gw.elastic_wave_speeds(**MATERIAL)
    cp0, cg0 = gw.velocities(50e3, 10e-3, "SH0", **MATERIAL)
    assert cp0 == cs
    assert cg0 == cs

    cp1, cg1 = gw.velocities(200e3, 10e-3, "SH1", **MATERIAL)
    cutoff = cs / (2 * 10e-3)
    factor = np.sqrt(1 - (cutoff / 200e3) ** 2)
    np.testing.assert_allclose(cp1, cs / factor, rtol=2e-15)
    np.testing.assert_allclose(cg1, cs * factor, rtol=2e-15)

    cp_below, cg_below = gw.velocities(100e3, 10e-3, "SH1", **MATERIAL)
    assert np.isnan(cp_below)
    assert np.isnan(cg_below)


def test_group_velocity_to_thickness_round_trip():
    true_thickness = np.array([8, 9, 10, 11, 12], dtype=float) * 1e-3
    _, group_velocity = gw.velocities(50e3, true_thickness, "A0", **MATERIAL)
    recovered = gw.thickness_from_group_velocity(
        group_velocity,
        50e3,
        "A0",
        [7e-3, 13e-3],
        n_samples=121,
        **MATERIAL,
    )
    np.testing.assert_allclose(recovered, true_thickness, rtol=0, atol=2e-8)

    phase_velocity, _ = gw.velocities(50e3, recovered, "A0", **MATERIAL)
    assert phase_velocity.shape == true_thickness.shape
    assert np.all(np.isfinite(phase_velocity))


def test_group_velocity_mapping_rejects_ambiguous_branch():
    with pytest.raises(ValueError, match="not monotonic"):
        gw.thickness_from_group_velocity(
            3000.0,
            100e3,
            "A0",
            [5e-3, 30e-3],
            n_samples=101,
            **MATERIAL,
        )


def test_material_specification_is_explicit():
    with pytest.raises(ValueError, match="either E/nu/rho or cl/cs/rho"):
        gw.velocities(50e3, 10e-3, "A0", E=200e9, nu=0.3, rho=7800, cl=5900, cs=3200)
    with pytest.raises(ValueError, match="A0 and S0 only"):
        gw.velocities(50e3, 10e-3, "A1", **MATERIAL)
