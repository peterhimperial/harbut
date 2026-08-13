from __future__ import annotations

import numpy as np


def first_derivative(field, dx):
    """First-derivative quadratic regularisation and exact discrete gradient.

    The field is x-first. Forward differences are used wherever the adjacent
    node exists, matching MATLAB ``getGrad1st``.
    """
    values = np.asarray(field, dtype=float)
    if values.ndim != 2:
        raise ValueError("field must have shape (nx, ny)")
    dx = float(dx)
    if not np.isfinite(dx) or dx <= 0:
        raise ValueError("dx must be finite and positive")

    x_diff = (values[1:, :] - values[:-1, :]) / dx
    y_diff = (values[:, 1:] - values[:, :-1]) / dx
    cost = float(np.sum(x_diff**2) + np.sum(y_diff**2))

    gradient = np.zeros_like(values)
    gradient[:-1, :] -= 2 * x_diff / dx
    gradient[1:, :] += 2 * x_diff / dx
    gradient[:, :-1] -= 2 * y_diff / dx
    gradient[:, 1:] += 2 * y_diff / dx
    return cost, gradient


def second_derivative(field, dx):
    """Second-derivative quadratic regularisation and exact discrete gradient.

    The penalty is the historical HARBUT sum of squared dxx, dyy and dxy
    values on interior nodes. In particular, the mixed derivative is counted
    once rather than with the factor two used by a Hessian Frobenius norm.
    """
    values = np.asarray(field, dtype=float)
    if values.ndim != 2:
        raise ValueError("field must have shape (nx, ny)")
    if values.shape[0] < 3 or values.shape[1] < 3:
        raise ValueError("field must be at least 3 by 3")
    dx = float(dx)
    if not np.isfinite(dx) or dx <= 0:
        raise ValueError("dx must be finite and positive")

    dx2 = dx**2
    qxx = np.zeros_like(values)
    qyy = np.zeros_like(values)
    qxy = np.zeros_like(values)

    qxx[1:-1, 1:-1] = (
        values[:-2, 1:-1] - 2 * values[1:-1, 1:-1] + values[2:, 1:-1]
    ) / dx2
    qyy[1:-1, 1:-1] = (
        values[1:-1, :-2] - 2 * values[1:-1, 1:-1] + values[1:-1, 2:]
    ) / dx2
    qxy[1:-1, 1:-1] = (
        values[2:, 2:]
        - values[2:, :-2]
        - values[:-2, 2:]
        + values[:-2, :-2]
    ) / (4 * dx2)

    cost = float(np.sum(qxx**2 + qyy**2 + qxy**2))
    gradient = np.zeros_like(values)

    q = qxx[1:-1, :]
    gradient[:-2, :] += 2 * q / dx2
    gradient[1:-1, :] -= 4 * q / dx2
    gradient[2:, :] += 2 * q / dx2

    q = qyy[:, 1:-1]
    gradient[:, :-2] += 2 * q / dx2
    gradient[:, 1:-1] -= 4 * q / dx2
    gradient[:, 2:] += 2 * q / dx2

    q = qxy[1:-1, 1:-1] / (2 * dx2)
    gradient[2:, 2:] += q
    gradient[2:, :-2] -= q
    gradient[:-2, 2:] -= q
    gradient[:-2, :-2] += q
    return cost, gradient


def total_variation(field):
    """Historical one-sided HARBUT total variation and exact subgradient."""
    values = np.asarray(field, dtype=float)
    if values.ndim != 2:
        raise ValueError("field must have shape (nx, ny)")
    if values.shape[0] < 2 or values.shape[1] < 2:
        raise ValueError("field must be at least 2 by 2")

    dx_back = values[1:, 1:] - values[:-1, 1:]
    dy_back = values[1:, 1:] - values[1:, :-1]
    magnitude = np.sqrt(dx_back**2 + dy_back**2)
    cost = float(np.sum(magnitude))

    x_weight = np.zeros_like(magnitude)
    y_weight = np.zeros_like(magnitude)
    nonzero = magnitude > 0
    x_weight[nonzero] = dx_back[nonzero] / magnitude[nonzero]
    y_weight[nonzero] = dy_back[nonzero] / magnitude[nonzero]

    gradient = np.zeros_like(values)
    gradient[1:, 1:] += x_weight + y_weight
    gradient[:-1, 1:] -= x_weight
    gradient[1:, :-1] -= y_weight
    return cost, gradient
