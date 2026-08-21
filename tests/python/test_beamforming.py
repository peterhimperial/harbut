import numpy as np
import pytest

from harbut import beamform
from harbut import _beamforming


def _points(x, y):
    return np.column_stack((x, y))


def test_homogeneous_beamforming_matches_matlab_reference(matlab_reference):
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming
    sources = _points(bf.sx, bf.sy)
    receivers = _points(bf.rx, bf.ry)
    image = beamform(bf.kMat, bf.freq, bf.c0, sources, receivers, bf.gx, bf.gy)
    np.testing.assert_allclose(image, outputs.beamformingHomogeneous,
                               rtol=0, atol=2e-6)


def test_overlap_beamforming_matches_matlab_reference(matlab_reference):
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming
    transducers = _points(bf.sx, bf.sy)
    image = beamform(
        bf.kMatOverlap, bf.freq, bf.c0,
        transducers, transducers, bf.gx, bf.gy)
    np.testing.assert_allclose(image, outputs.beamformingOverlapHomogeneous,
                               rtol=0, atol=2e-6)


def test_unit_beam_pattern_matches_no_beam(matlab_reference):
    bf = matlab_reference["inputs"].beamforming
    sources = _points(bf.sx, bf.sy)
    receivers = _points(bf.rx, bf.ry)
    dx = bf.gx[1] - bf.gx[0]
    centre = (np.mean(bf.gx), np.mean(bf.gy))
    no_beam = _beamforming.beamform(
        bf.kMat, bf.freq, bf.c0, sources, receivers,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1])
    unit_beam = _beamforming.beamform(
        bf.kMat, bf.freq, bf.c0, sources, receivers,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1],
        beam_values=np.ones(181, dtype=complex), dtheta=np.pi/360)
    np.testing.assert_array_equal(unit_beam, no_beam)


def test_low_level_explicit_beam_validation(matlab_reference):
    bf = matlab_reference["inputs"].beamforming
    sources = _points(bf.sx, bf.sy)
    receivers = _points(bf.rx, bf.ry)
    dx = bf.gx[1] - bf.gx[0]
    centre = (np.mean(bf.gx), np.mean(bf.gy))
    args = (
        bf.kMat, bf.freq, bf.c0, sources, receivers,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1],
    )

    with pytest.raises(ValueError, match="non-empty one-dimensional"):
        _beamforming.beamform(*args, beam_values=[], dtheta=0.1)
    with pytest.raises(ValueError, match="finite values"):
        _beamforming.beamform(
            *args, beam_values=np.array([1.0, np.nan]), dtheta=0.1)
    with pytest.raises(ValueError, match="finite and positive"):
        _beamforming.beamform(*args, beam_values=np.ones(3), dtheta=0.0)


def test_background_beamforming_matches_matlab_reference(matlab_reference):
    pytest.importorskip("eikonal_solver")
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming
    sources = _points(bf.sx, bf.sy)
    receivers = _points(bf.rx, bf.ry)
    image = beamform(
        bf.kMat, bf.freq, bf.c0, sources, receivers, bf.gx, bf.gy,
        background_velocity=bf.backgroundVelocity,
        background_gx=bf.gx, background_gy=bf.gy)
    np.testing.assert_allclose(image, outputs.beamformingBackground,
                               rtol=0, atol=2e-6)


def test_overlap_background_beamforming_matches_matlab_reference(matlab_reference):
    pytest.importorskip("eikonal_solver")
    outputs = matlab_reference["outputs"]
    bf = matlab_reference["inputs"].beamforming
    transducers = _points(bf.sx, bf.sy)
    image = beamform(
        bf.kMatOverlap, bf.freq, bf.c0,
        transducers, transducers, bf.gx, bf.gy,
        background_velocity=bf.backgroundVelocity,
        background_gx=bf.gx, background_gy=bf.gy)
    np.testing.assert_allclose(image, outputs.beamformingOverlapBackground,
                               rtol=0, atol=2e-6)


def test_coordinate_permutation_does_not_change_beamforming(matlab_reference):
    bf = matlab_reference["inputs"].beamforming
    sources = _points(bf.sx, bf.sy)
    receivers = _points(bf.rx, bf.ry)
    baseline = beamform(
        bf.kMat, bf.freq, bf.c0, sources, receivers, bf.gx, bf.gy
    )

    source_order = np.array([3, 0, 8, 1, 11, 5, 2, 10, 7, 4, 9, 6])
    receiver_order = np.array([5, 0, 11, 2, 8, 13, 1, 9, 4, 12, 7, 3, 10, 6])
    permuted = beamform(
        bf.kMat[np.ix_(receiver_order, source_order)],
        bf.freq,
        bf.c0,
        sources[source_order],
        receivers[receiver_order],
        bf.gx,
        bf.gy,
    )
    np.testing.assert_allclose(permuted, baseline, rtol=0, atol=2e-6)


def test_low_level_distortion_dispatch_without_eikonal(matlab_reference):
    """Exercise distorted core paths without requiring eikonal_solver."""
    bf = matlab_reference["inputs"].beamforming
    sources = _points(bf.sx, bf.sy)
    receivers = _points(bf.rx, bf.ry)
    dx = bf.gx[1] - bf.gx[0]
    centre = (np.mean(bf.gx), np.mean(bf.gy))

    source_zero = np.zeros((bf.gx.size, bf.gy.size, sources.shape[0]))
    receiver_zero = np.zeros((bf.gx.size, bf.gy.size, receivers.shape[0]))

    general_homogeneous = _beamforming.beamform(
        bf.kMat, bf.freq, bf.c0, sources, receivers,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1])
    general_distorted = _beamforming.beamform(
        bf.kMat, bf.freq, bf.c0, sources, receivers,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1],
        source_distortion=source_zero, receiver_distortion=receiver_zero)
    np.testing.assert_array_equal(general_distorted, general_homogeneous)

    overlap_homogeneous = _beamforming.beamform(
        bf.kMatOverlap, bf.freq, bf.c0, sources, sources,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1])
    overlap_distorted = _beamforming.beamform(
        bf.kMatOverlap, bf.freq, bf.c0, sources, sources,
        bf.gx.size, bf.gy.size, dx, centre[0], centre[1],
        source_distortion=source_zero)
    np.testing.assert_array_equal(overlap_distorted, overlap_homogeneous)

    with pytest.raises(RuntimeError, match="receiver distortion"):
        _beamforming.beamform(
            bf.kMat, bf.freq, bf.c0, sources, receivers,
            bf.gx.size, bf.gy.size, dx, centre[0], centre[1],
            source_distortion=source_zero)
