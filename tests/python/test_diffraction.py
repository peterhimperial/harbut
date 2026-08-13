import numpy as np

from harbut import bf_to_dt


def test_bf_to_dt_matches_matlab_reference(matlab_reference):
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming

    velocity, object_function = bf_to_dt(
        outputs.beamformingHomogeneous, bf.gx, bf.gy,
        bf.c0, bf.freq, bf.kLims)
    np.testing.assert_allclose(velocity, outputs.dtHomogeneousVelocity,
                               rtol=0, atol=1e-10)
    np.testing.assert_allclose(object_function, outputs.dtHomogeneousObject,
                               rtol=0, atol=1e-10)

    velocity_bg, object_bg = bf_to_dt(
        outputs.beamformingBackground, bf.gx, bf.gy,
        bf.c0, bf.freq, bf.kLims,
        background_velocity=bf.backgroundVelocity,
        background_gx=bf.gx, background_gy=bf.gy)
    np.testing.assert_allclose(velocity_bg, outputs.dtBackgroundVelocity,
                               rtol=0, atol=1e-10)
    np.testing.assert_allclose(object_bg, outputs.dtBackgroundObject,
                               rtol=0, atol=1e-10)


def test_zero_field_recovers_background(matlab_reference):
    bf = matlab_reference["inputs"].beamforming
    velocity, object_function = bf_to_dt(
        np.zeros((bf.gx.size, bf.gy.size)), bf.gx, bf.gy,
        bf.c0, bf.freq, bf.kLims,
        background_velocity=bf.backgroundVelocity,
        background_gx=bf.gx, background_gy=bf.gy)
    np.testing.assert_allclose(object_function, 0, rtol=0, atol=1e-14)
    np.testing.assert_allclose(velocity, bf.backgroundVelocity, rtol=0, atol=1e-10)
