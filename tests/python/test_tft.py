import numpy as np
import pytest

from harbut import tft_reconstruct
from harbut.regularisation import (
    first_derivative,
    second_derivative,
    total_variation,
)


def _points(x, y):
    return np.column_stack((x, y))


def test_python_regularisation_matches_matlab_reference(matlab_reference):
    outputs = matlab_reference["outputs"].regularisation
    reg = matlab_reference["inputs"].regularisation

    first_cost, first_gradient = first_derivative(reg.field, reg.dx)
    second_cost, second_gradient = second_derivative(reg.field, reg.dx)
    tv_cost, tv_gradient = total_variation(reg.field)

    np.testing.assert_allclose(first_cost, outputs.firstCost, rtol=0, atol=1e-12)
    np.testing.assert_allclose(first_gradient, outputs.firstGradient,
                               rtol=0, atol=1e-10)
    np.testing.assert_allclose(second_cost, outputs.secondCost, rtol=0, atol=1e-8)
    np.testing.assert_allclose(second_gradient, outputs.secondGradient,
                               rtol=0, atol=1e-6)
    np.testing.assert_allclose(tv_cost, outputs.tvCost, rtol=0, atol=1e-14)
    np.testing.assert_allclose(tv_gradient, outputs.tvGradient,
                               rtol=0, atol=1e-12)



def test_python_regularisation_gradients_by_finite_difference(matlab_reference):
    reg = matlab_reference["inputs"].regularisation
    field = np.asarray(reg.field, dtype=float)
    x, y = np.meshgrid(
        np.arange(field.shape[0]), np.arange(field.shape[1]), indexing="ij")
    direction = np.sin(0.37*x + 0.23*y) + 0.3*np.cos(0.19*x - 0.41*y)
    direction /= np.linalg.norm(direction)
    eta = 1e-9

    for function in (first_derivative, second_derivative):
        cost, gradient = function(field, reg.dx)
        plus, _ = function(field + eta*direction, reg.dx)
        minus, _ = function(field - eta*direction, reg.dx)
        finite_difference = (plus - minus)/(2*eta)
        analytic = float(np.sum(gradient*direction))
        scale = max(abs(finite_difference), abs(analytic), 1.0)
        assert abs(finite_difference - analytic)/scale < 1e-6

    cost, gradient = total_variation(field)
    plus, _ = total_variation(field + eta*direction)
    minus, _ = total_variation(field - eta*direction)
    finite_difference = (plus - minus)/(2*eta)
    analytic = float(np.sum(gradient*direction))
    scale = max(abs(finite_difference), abs(analytic), 1.0)
    assert abs(finite_difference - analytic)/scale < 1e-6

def test_tft_matches_matlab_reference(matlab_reference):
    pytest.importorskip("eikonal_solver")
    outputs = matlab_reference["outputs"]
    tft = matlab_reference["inputs"].tft
    sources = _points(tft.sx, tft.sy)
    receivers = _points(tft.rx, tft.ry)

    velocity = tft_reconstruct(
        outputs.tftInputTimes,
        tft.c0,
        sources,
        receivers,
        tft.gx,
        tft.gy,
        tft.nIts,
        tft.gradFact,
        0.0,
        0.0,
        0.0,
    )
    # The two language bindings call the same eikonal/ray C++ core. The
    # optimiser trajectory is nevertheless sensitive to tiny differences in
    # floating-point reduction order between MATLAB and NumPy; the frozen
    # three-iteration fixture differs by about 2e-3 m/s at worst.
    np.testing.assert_allclose(velocity, outputs.tft, rtol=0, atol=3e-3)


def test_zero_iteration_returns_supplied_background(matlab_reference):
    pytest.importorskip("eikonal_solver")
    tft = matlab_reference["inputs"].tft
    sources = _points(tft.sx, tft.sy)
    receivers = _points(tft.rx, tft.ry)
    x, y = np.meshgrid(tft.gx, tft.gy, indexing="ij")
    background = tft.c0 + 12 * np.exp(-((x + 1e-3)**2 + (y - 2e-3)**2)/(7e-3)**2)

    velocity = tft_reconstruct(
        np.zeros((receivers.shape[0], sources.shape[0])),
        tft.c0,
        sources,
        receivers,
        tft.gx,
        tft.gy,
        0,
        tft.gradFact,
        background_velocity=background,
        background_gx=tft.gx,
        background_gy=tft.gy,
    )
    np.testing.assert_allclose(velocity, background, rtol=0, atol=1e-12)


def test_tft_rejects_wrong_data_shape(matlab_reference):
    tft = matlab_reference["inputs"].tft
    sources = _points(tft.sx, tft.sy)
    receivers = _points(tft.rx, tft.ry)
    with pytest.raises(ValueError, match="n_receivers, n_sources"):
        tft_reconstruct(
            np.zeros((sources.shape[0], receivers.shape[0] + 1)),
            tft.c0,
            sources,
            receivers,
            tft.gx,
            tft.gy,
            1,
            tft.gradFact,
        )
