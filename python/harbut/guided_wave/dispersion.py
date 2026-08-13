"""Dispersion of Lamb and shear-horizontal waves in isotropic plates."""

from __future__ import annotations

import math
import re

import numpy as np

from .material import elastic_constants, elastic_wave_speeds


_LAMB_SCAN_POINTS = 360


def _parse_mode(mode):
    text = str(mode).strip().upper()
    match = re.fullmatch(r"(A|S|SH)(\d+)", text)
    if match is None:
        raise ValueError("mode must look like 'A0', 'S0', 'SH0' or 'SH1'")
    family, order_text = match.groups()
    order = int(order_text)
    if family in {"A", "S"} and order != 0:
        raise ValueError("this solver currently supports Lamb modes A0 and S0 only")
    return family, order


def _broadcast_frequency_thickness(frequency, thickness):
    frequency = np.asarray(frequency, dtype=float)
    thickness = np.asarray(thickness, dtype=float)
    try:
        frequency, thickness = np.broadcast_arrays(frequency, thickness)
    except ValueError as exc:
        raise ValueError("frequency and thickness must be broadcast-compatible") from exc
    if np.any(~np.isfinite(frequency)) or np.any(frequency <= 0):
        raise ValueError("frequency must contain positive finite values")
    if np.any(~np.isfinite(thickness)) or np.any(thickness <= 0):
        raise ValueError("thickness must contain positive finite values")
    return frequency, thickness


def _poisson_from_speeds(cl, cs):
    return (cl * cl - 2.0 * cs * cs) / (2.0 * (cl * cl - cs * cs))


def _lamb_residual(cp, fd, cl, cs, family):
    """Stable real Rayleigh-Lamb residual for real phase velocity."""
    z = math.pi * fd / cp  # k * half-thickness

    if cp < cs:
        alpha = math.sqrt(max(0.0, 1.0 - (cp / cl) ** 2))
        beta = math.sqrt(max(0.0, 1.0 - (cp / cs) ** 2))
        factor = (1.0 + beta * beta) ** 2
        tanh_alpha = math.tanh(alpha * z)
        tanh_beta = math.tanh(beta * z)
        if family == "S":
            return factor * tanh_beta - 4.0 * alpha * beta * tanh_alpha
        return factor * tanh_alpha - 4.0 * alpha * beta * tanh_beta

    # Fundamental S0 can lie between cs and cl. A0 is always found below cs.
    alpha = math.sqrt(max(0.0, 1.0 - (cp / cl) ** 2))
    beta = math.sqrt(max(0.0, (cp / cs) ** 2 - 1.0))
    factor = (beta * beta - 1.0) ** 2
    angle = beta * z
    tanh_alpha = math.tanh(alpha * z)
    if family == "S":
        return factor * math.sin(angle) - 4.0 * alpha * beta * math.cos(angle) * tanh_alpha
    return 4.0 * alpha * beta * math.sin(angle) + factor * math.cos(angle) * tanh_alpha


def _bisect_root(function, left, right, *, iterations=70):
    f_left = function(left)
    f_right = function(right)
    if f_left == 0.0:
        return left
    if f_right == 0.0:
        return right
    if f_left * f_right > 0.0:
        raise RuntimeError("internal root bracket does not change sign")
    for _ in range(iterations):
        middle = 0.5 * (left + right)
        f_middle = function(middle)
        if f_middle == 0.0:
            return middle
        if f_left * f_middle <= 0.0:
            right = middle
            f_right = f_middle
        else:
            left = middle
            f_left = f_middle
    return 0.5 * (left + right)


def _roots_in_interval(fd, cl, cs, family, lower, upper):
    if not lower < upper:
        return []
    grid = np.geomspace(lower, upper, _LAMB_SCAN_POINTS)
    residual = np.array([_lamb_residual(float(c), fd, cl, cs, family) for c in grid])
    roots = []
    for i in range(grid.size - 1):
        left_value = residual[i]
        right_value = residual[i + 1]
        if not np.isfinite(left_value) or not np.isfinite(right_value):
            continue
        if left_value == 0.0:
            root = float(grid[i])
        elif left_value * right_value < 0.0:
            root = _bisect_root(
                lambda c: _lamb_residual(c, fd, cl, cs, family),
                float(grid[i]),
                float(grid[i + 1]),
            )
        else:
            continue
        if not roots or abs(root - roots[-1]) > 1e-8 * root:
            roots.append(root)
    return roots


def _lamb_phase_velocity(fd, family, cl, cs):
    nu = _poisson_from_speeds(cl, cs)
    E_over_rho = 2.0 * cs * cs * (1.0 + nu)
    thin_plate_estimate = math.sqrt(
        2.0 * math.pi * fd * math.sqrt(E_over_rho / (12.0 * (1.0 - nu * nu)))
    )
    lower = max(cs * 1e-5, min(0.2 * cs, 0.1 * thin_plate_estimate))
    separation = 1e-8

    roots = _roots_in_interval(fd, cl, cs, family, lower, cs * (1.0 - separation))
    if family == "S":
        roots.extend(
            _roots_in_interval(
                fd,
                cl,
                cs,
                family,
                cs * (1.0 + separation),
                cl * (1.0 - separation),
            )
        )
    if not roots:
        raise RuntimeError(
            f"failed to locate the {family}0 Rayleigh-Lamb root at frequency-thickness {fd:g} Hz m"
        )
    return min(roots)


def _lamb_velocities_scalar(frequency, thickness, family, cl, cs):
    fd = frequency * thickness
    cp = _lamb_phase_velocity(fd, family, cl, cs)

    # For an isotropic plate cp is a function only of frequency-thickness x.
    # k = 2*pi*f/cp(x), so cg = cp / (1 - x/cp * dcp/dx).
    delta = min(max(1e-4 * fd, 1e-8), 0.25 * fd)
    cp_minus = _lamb_phase_velocity(fd - delta, family, cl, cs)
    cp_plus = _lamb_phase_velocity(fd + delta, family, cl, cs)
    dcp_dfd = (cp_plus - cp_minus) / (2.0 * delta)
    cg = cp / (1.0 - fd * dcp_dfd / cp)
    return cp, cg


def _sh_velocities_scalar(frequency, thickness, order, cs):
    if order == 0:
        return cs, cs
    cutoff = order * cs / (2.0 * thickness)
    if frequency <= cutoff:
        return math.nan, math.nan
    factor = math.sqrt(1.0 - (cutoff / frequency) ** 2)
    return cs / factor, cs * factor


def velocities(
    frequency,
    thickness,
    mode,
    *,
    E=None,
    nu=None,
    rho=None,
    cl=None,
    cs=None,
):
    """Return phase and group velocity for an isotropic traction-free plate.

    Parameters
    ----------
    frequency, thickness : array_like
        Frequency in Hz and full plate thickness in metres. Inputs are
        broadcast using NumPy rules.
    mode : str
        ``"A0"`` or ``"S0"`` for fundamental Lamb modes, or ``"SHn"`` for
        a shear-horizontal mode such as ``"SH1"``.
    E, nu, rho : float, optional
        Isotropic Young's modulus, Poisson's ratio and density.
    cl, cs, rho : float, optional
        Alternative bulk longitudinal/shear-wave speeds and density.

    Returns
    -------
    cp, cg : ndarray or float
        Phase and group velocities in m/s. SH modes below cutoff return NaN.
    """
    family, order = _parse_mode(mode)
    cl_value, cs_value = elastic_wave_speeds(E=E, nu=nu, rho=rho, cl=cl, cs=cs)
    frequency, thickness = _broadcast_frequency_thickness(frequency, thickness)

    cp = np.empty(frequency.shape, dtype=float)
    cg = np.empty(frequency.shape, dtype=float)
    for index in np.ndindex(frequency.shape):
        f = float(frequency[index])
        d = float(thickness[index])
        if family == "SH":
            cp[index], cg[index] = _sh_velocities_scalar(f, d, order, cs_value)
        else:
            cp[index], cg[index] = _lamb_velocities_scalar(f, d, family, cl_value, cs_value)

    if cp.ndim == 0:
        return float(cp), float(cg)
    return cp, cg
