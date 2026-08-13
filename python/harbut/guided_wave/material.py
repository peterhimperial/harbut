"""Isotropic elastic-material conversions used by guided-wave calculations."""

from __future__ import annotations

import math


def elastic_wave_speeds(*, E=None, nu=None, rho=None, cl=None, cs=None):
    """Return bulk longitudinal and shear-wave speeds.

    Specify either ``E, nu, rho`` or ``cl, cs, rho``.  The second form is
    accepted so material data already expressed as bulk wave speeds can be
    passed through the same guided-wave API.
    """
    using_moduli = E is not None or nu is not None
    using_speeds = cl is not None or cs is not None

    if using_moduli and using_speeds:
        raise ValueError("specify either E/nu/rho or cl/cs/rho, not both")
    if rho is None or not math.isfinite(float(rho)) or float(rho) <= 0:
        raise ValueError("rho must be a positive finite scalar")
    rho = float(rho)

    if using_moduli:
        if E is None or nu is None:
            raise ValueError("E, nu and rho must be supplied together")
        E = float(E)
        nu = float(nu)
        if not math.isfinite(E) or E <= 0:
            raise ValueError("E must be a positive finite scalar")
        if not math.isfinite(nu) or not (-1.0 < nu < 0.5):
            raise ValueError("nu must satisfy -1 < nu < 0.5")
        cl_value = math.sqrt(E * (1.0 - nu) / (rho * (1.0 + nu) * (1.0 - 2.0 * nu)))
        cs_value = math.sqrt(E / (2.0 * rho * (1.0 + nu)))
        return cl_value, cs_value

    if not using_speeds or cl is None or cs is None:
        raise ValueError("specify either E/nu/rho or cl/cs/rho")
    cl = float(cl)
    cs = float(cs)
    if not math.isfinite(cl) or not math.isfinite(cs) or cl <= 0 or cs <= 0:
        raise ValueError("cl and cs must be positive finite scalars")
    if cl * cl <= (4.0 / 3.0) * cs * cs:
        raise ValueError("cl and cs do not describe a stable isotropic material")
    return cl, cs


def elastic_constants(*, cl, cs, rho):
    """Return ``(E, nu)`` for an isotropic material from ``cl, cs, rho``."""
    cl, cs = elastic_wave_speeds(cl=cl, cs=cs, rho=rho)
    rho = float(rho)
    nu = (cl * cl - 2.0 * cs * cs) / (2.0 * (cl * cl - cs * cs))
    E = 2.0 * rho * cs * cs * (1.0 + nu)
    return E, nu
