import warnings

import numpy as np
import pytest

from harbut import reconstruct


def test_reconstruct_matches_matlab_homogeneous(matlab_reference):
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming
    sources = np.column_stack((bf.sx, bf.sy))
    receivers = np.column_stack((bf.rx, bf.ry))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        velocity, object_function, beamformed = reconstruct(
            bf.kMat, bf.freq, bf.c0, sources, receivers,
            bf.gx, bf.gy, bf.kLims)
    np.testing.assert_allclose(beamformed, outputs.beamformingHomogeneous,
                               rtol=0, atol=2e-6)
    np.testing.assert_allclose(object_function, outputs.dtHomogeneousObject,
                               rtol=0, atol=5e-6)
    np.testing.assert_allclose(velocity, outputs.dtHomogeneousVelocity,
                               rtol=0, atol=1e-8)


def test_reconstruct_matches_matlab_background(matlab_reference):
    pytest.importorskip("eikonal_solver")
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming
    sources = np.column_stack((bf.sx, bf.sy))
    receivers = np.column_stack((bf.rx, bf.ry))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        velocity, object_function, beamformed = reconstruct(
            bf.kMat, bf.freq, bf.c0, sources, receivers,
            bf.gx, bf.gy, bf.kLims,
            background_velocity=bf.backgroundVelocity,
            background_gx=bf.gx, background_gy=bf.gy)
    np.testing.assert_allclose(beamformed, outputs.beamformingBackground,
                               rtol=0, atol=2e-6)
    np.testing.assert_allclose(object_function, outputs.dtBackgroundObject,
                               rtol=0, atol=5e-6)
    np.testing.assert_allclose(velocity, outputs.dtBackgroundVelocity,
                               rtol=0, atol=1e-8)
