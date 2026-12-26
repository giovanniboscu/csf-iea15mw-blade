"""Shared horizontal-section projection for the IEA 15 MW blade.

projected:
    Original orthogonal projection onto the global XY plane.

affine:
    Local affine approximation of a horizontal intersection
    through an inclined blade section.

    Exact for a straight inclined prism with constant section.
    Approximate for variable geometry, twist and axis curvature.

The affine correction assumes that the blade axis lies in
the global XZ plane. It does not modify the CSF core.
"""

import os
import numpy as np


PROJECTION_MODES = ("projected", "affine")


def projection_mode():
    """Read and validate the requested projection convention."""
    mode = os.environ.get(
        "CSF_BLADE_PROJECTION", "projected"
    )

    if mode not in PROJECTION_MODES:
        raise ValueError(
            f"Invalid CSF_BLADE_PROJECTION={mode!r}; "
            f"expected one of {PROJECTION_MODES}"
        )

    return mode


def correct_xy(xy, axis, u, v, mode):
    """Apply the selected convention to global XY coordinates."""
    if mode not in PROJECTION_MODES:
        raise ValueError(f"Unknown projection mode: {mode!r}")

    if mode == "projected":
        return xy

    axis = np.asarray(axis, dtype=float)
    u = np.asarray(u, dtype=float)
    v = np.asarray(v, dtype=float)

    t = np.cross(u, v)
    norm = np.linalg.norm(t)

    if not np.isfinite(norm) or norm <= 0.0:
        raise ValueError("Invalid section frame")

    t = t / norm

    if abs(t[1]) > 1e-10:
        raise ValueError(
            "Affine projection requires an axis in the XZ plane"
        )

    c = float(t[2])

    if c <= 0.0:
        raise ValueError(
            "Affine projection requires a positive axial Z component"
        )

    result = np.array(xy, dtype=float, copy=True)

    result[:, 0] = (
        axis[0] + (result[:, 0] - axis[0]) / (c * c)
    )

    return result


def project_local(p, axis, u, v, mode):
    """Transform local section coordinates and project to XY."""
    xyz = (
        axis
        + p[:, 0, None] * u
        + p[:, 1, None] * v
    )

    return correct_xy(xyz[:, :2], axis, u, v, mode)
