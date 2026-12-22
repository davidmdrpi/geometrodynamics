"""
Throat slopes of the radial eigenfunctions and their ratios.

    α_q(l, n) = (du_{l,n}/dr)|_wall / |(du_{1,0}/dr)|_wall|

so α_q(1, 0) = ±1 by construction.

What these numbers are.  The eigenfunctions vanish on a Dirichlet wall at
``rs + wall_offset``, not at the horizon.  The slope is evaluated at that wall
with the Chebyshev derivative of the eigensolver, so it converges in the grid.
It still depends on two choices: the wall position, and the unit-maximum
normalisation of ``u``.  An eigenfunction has no intrinsic amplitude, so the
slope is a model input for a charge, not a derived charge.  In the ratio α_q the
normalisation convention remains but the units cancel.

Before December 2026 the slope came from a straight-line fit through ``R_MID``
over the first grid nodes.  Those nodes move toward the wall as the grid is
refined while the origin of the fit stayed at ``R_MID``, so the result fell
without limit (185.7, 52.0, 13.3, 5.9 at N = 40, 80, 160, 240).
"""

import numpy as np

from geometrodynamics.constants import R_MID
from geometrodynamics.tangherlini.radial import _cheb_diff, r_to_rstar


def throat_du_drstar(fn: dict, r_mid: float = R_MID) -> float:
    """``du/dr*`` at the inner wall, by Chebyshev differentiation.

    ``fn`` needs ``r_phys`` and ``u_half`` on the full ``N + 1`` nodes returned by
    ``solve_radial_modes`` (or any grid built the same way in ``r*``).
    """
    r = np.asarray(fn["r_phys"], dtype=float)
    u = np.asarray(fn["u_half"], dtype=float)
    if r.ndim != 1 or r.shape != u.shape or len(r) < 3:
        raise ValueError("r_phys and u_half must be matching 1-D arrays")
    ends = [float(r_to_rstar(r[0], r_mid)), float(r_to_rstar(r[-1], r_mid))]
    half = (ends[1] - ends[0]) / 2.0
    x, D = _cheb_diff(len(r) - 1)
    expected = ends[0] + half * (1.0 - x)
    if half <= 0 or np.max(np.abs(r_to_rstar(r, r_mid) - expected)) > 1e-6 * half:
        raise ValueError("throat slope needs the Chebyshev grid in r*")
    # `_cheb_diff` returns −d/dx on descending nodes, and x falls as r* rises,
    # so the two signs cancel.
    return float((D[0] @ u) / half)


def throat_du_dr(fn: dict, r_mid: float = R_MID) -> float:
    """``du/dr = (du/dr*) / f`` at the inner wall, ``f = 1 − (r_mid/r)²``."""
    r_wall = float(np.asarray(fn["r_phys"], dtype=float)[0])
    return throat_du_drstar(fn, r_mid) / (1.0 - (r_mid / r_wall) ** 2)


def derive_alpha_q(modes: dict[int, dict], r_mid: float = R_MID) -> dict:
    """Build the α_q table for all computed (l, n=0) ground-state modes.

    Parameters
    ----------
    modes : dict mapping l → {'omega': ..., 'funcs': [...], ...}
        As returned by computing solve_radial_modes for each l.

    Returns
    -------
    dict mapping (l, 0) → float
        Signed ratio A_{l,0} / |A_{1,0}|.
    """
    A_ref = abs(throat_du_dr(modes[1]["funcs"][0], r_mid))
    return {(l, 0): float(throat_du_dr(data["funcs"][0], r_mid) / A_ref)
            for l, data in modes.items()}
