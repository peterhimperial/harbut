import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import harbut
from harbut import _eikonal


def _small_problem():
    gx = np.arange(-2, 3, dtype=float) * 1e-3
    gy = gx.copy()
    points = np.array([[-2e-3, 0.0], [0.0, 2e-3], [2e-3, 0.0]])
    k_mat = np.zeros((3, 3), dtype=complex)
    return gx, gy, points, k_mat


def _missing_eikonal(_name):
    raise ModuleNotFoundError("forced missing eikonal_solver")


def test_import_harbut_does_not_import_eikonal():
    repo_root = Path(__file__).resolve().parents[2]
    code = (
        "import sys; import harbut; "
        "assert 'eikonal_solver' not in sys.modules"
    )
    env = os.environ.copy()
    env["PYTHONPATH"] = str(repo_root / "python")
    subprocess.run([sys.executable, "-c", code], check=True, env=env)


def test_homogeneous_reconstruction_does_not_load_eikonal(monkeypatch):
    monkeypatch.setattr(_eikonal, "import_module", _missing_eikonal)
    gx, gy, points, k_mat = _small_problem()

    velocity, object_function, beamformed = harbut.reconstruct(
        k_mat, 1e6, 1500.0, points, points, gx, gy, [0.0, 1e4]
    )

    np.testing.assert_array_equal(velocity, np.full((5, 5), 1500.0))
    np.testing.assert_array_equal(object_function, np.zeros((5, 5)))
    np.testing.assert_array_equal(beamformed, np.zeros((5, 5)))


def test_explicit_tft_reports_missing_eikonal(monkeypatch):
    monkeypatch.setattr(_eikonal, "import_module", _missing_eikonal)
    gx, gy, points, _ = _small_problem()

    with pytest.raises(ImportError, match=(
            "TFT requires the separately maintained eikonal_solver.*"
            "homogeneous-background diffraction tomography remains available")):
        harbut.tft_reconstruct(
            np.zeros((3, 3)), 1500.0, points, points, gx, gy,
            n_iterations=0, gradient_scale=2.0,
        )


def test_explicit_background_reports_missing_eikonal(monkeypatch):
    monkeypatch.setattr(_eikonal, "import_module", _missing_eikonal)
    gx, gy, points, k_mat = _small_problem()
    x, y = np.meshgrid(gx, gy, indexing="ij")
    background = 1500.0 + 10.0 * np.exp(-(x**2 + y**2) / 1e-6)

    with pytest.raises(ImportError, match=(
            "Background-corrected beamforming requires the separately maintained "
            "eikonal_solver.*homogeneous-background diffraction tomography "
            "remains available")):
        harbut.reconstruct(
            k_mat, 1e6, 1500.0, points, points, gx, gy, [0.0, 1e4],
            background_velocity=background,
            background_gx=gx,
            background_gy=gy,
        )
