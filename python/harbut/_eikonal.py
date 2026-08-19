from __future__ import annotations

from importlib import import_module


def require_eikonal(operation: str):
    """Load the optional eikonal dependency for an explicit operation."""
    try:
        return import_module("eikonal_solver")
    except ImportError as exc:
        raise ImportError(
            f"{operation} requires the separately maintained eikonal_solver "
            "package. Install the eikonal_solver repository separately. "
            "Ordinary homogeneous-background diffraction tomography remains "
            "available without it."
        ) from exc
