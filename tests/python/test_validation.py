import numpy as np
import pytest

import harbut


def _small_geometry():
    gx = np.arange(-2, 3, dtype=float) * 1e-3
    gy = np.arange(-2, 3, dtype=float) * 1e-3
    sources = np.array([[-2e-3, 0.0], [0.0, 2e-3], [2e-3, 0.0]])
    receivers = sources.copy()
    k_mat = np.zeros((3, 3), dtype=complex)
    return gx, gy, sources, receivers, k_mat


def test_beamform_rejects_data_shape():
    gx, gy, sources, receivers, _ = _small_geometry()
    with pytest.raises(ValueError, match="n_receivers, n_sources"):
        harbut.beamform(np.zeros((2, 3)), 150e3, 1500, sources, receivers, gx, gy)


def test_beamform_rejects_mismatched_grid_spacing():
    gx, gy, sources, receivers, k_mat = _small_geometry()
    with pytest.raises(ValueError, match="same grid spacing"):
        harbut.beamform(k_mat, 150e3, 1500, sources, receivers, gx, gy * 1.1)


def test_beamform_requires_complete_background_coordinates():
    gx, gy, sources, receivers, k_mat = _small_geometry()
    with pytest.raises(ValueError, match="background_gx and background_gy"):
        harbut.beamform(
            k_mat, 150e3, 1500, sources, receivers, gx, gy,
            background_velocity=np.full((5, 5), 1500.0),
        )


def test_bf_to_dt_rejects_bad_filter_limits():
    gx, gy, *_ = _small_geometry()
    with pytest.raises(ValueError, match="k_limits"):
        harbut.bf_to_dt(np.zeros((5, 5)), gx, gy, 1500, 150e3, [0.9, 0.8])


def test_reconstruct_rejects_partial_background():
    gx, gy, sources, receivers, k_mat = _small_geometry()
    with pytest.raises(ValueError, match="background"):
        harbut.reconstruct(
            k_mat, 150e3, 1500, sources, receivers, gx, gy, [0.9, 1.0],
            background_velocity=np.full((5, 5), 1500.0),
        )


def test_tft_rejects_time_matrix_shape():
    gx, gy, sources, receivers, _ = _small_geometry()
    with pytest.raises(ValueError, match="n_receivers, n_sources"):
        harbut.tft_reconstruct(
            np.zeros((2, 3)), 1500, sources, receivers, gx, gy,
            n_iterations=0, gradient_scale=2.0,
        )


def test_tft_rejects_negative_regularisation_weight():
    gx, gy, sources, receivers, _ = _small_geometry()
    with pytest.raises(ValueError, match="first_weight"):
        harbut.tft_reconstruct(
            np.zeros((3, 3)), 1500, sources, receivers, gx, gy,
            n_iterations=0, gradient_scale=2.0, first_weight=-1.0,
        )
