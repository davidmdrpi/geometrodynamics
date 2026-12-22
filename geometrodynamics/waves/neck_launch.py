"""A detector that stays in the neck, with a coupling derived from the throat's breathing.

The neck of the finite handle has metric ``ds^2 + (s^2 + b^2) dOmega_3`` for |s| <= S.  Let its
radius vary, ``b -> b + q(t)``, at fixed mouth radius ``r_m = sin a``, so that
``S^2 = r_m^2 - b^2``.  For the conformal scalar in a background ``phi_0`` the action then has
the term ``q <h, phi>`` with ``h = -(dK/db) phi_0``.  No profile is chosen.  Two backgrounds are used:

* ``flux``: ``phi_0' = 1/r^3``, a static flux threading the neck.  ``h`` is odd.
* ``uniform``: ``phi_0 = 1``.  Every neck of the family is scalar flat, so only the curvature
  shells at the two mouths contribute.  ``h`` is even.

The antipodal map takes the neck to itself, s -> -s.  For a coupling of parity P, reading the neck
half a period later is therefore reading the antipode, up to the sign P.  The detector does not have
to be carried anywhere.  It must obey ``exp(-i pi w_d) = i P``: ``w_d = 3/2`` for even and ``5/2`` for
odd couplings, modulo 2.
"""

from __future__ import annotations

import math
from typing import Tuple

import numpy as np
from scipy.linalg import eigh

from .antipodal_complex_structure import _assemble_handle, _segments, handle_geometry
from .antipodal_detector import action_balance, response_error

PARITY = {"flux": -1, "uniform": 1}
DETECTOR_FREQUENCY = {"flux": 2.5, "uniform": 1.5}


def breathing_coefficient(a: float, s) -> np.ndarray:
    """``c(s)`` in ``dU/db = (1/2) int c phi_s^2 ds``: the change of ``r^3 phi_s^2``."""
    b, S = handle_geometry(a)
    r2 = np.asarray(s) ** 2 + b * b
    return r2 ** 1.5 * (3.0 * b * (1.0 - (np.asarray(s) / S) ** 2) / r2 + b / S ** 2)


def mouth_shell(a: float) -> float:
    """``m`` in ``dU/db = -(1/2) m phi(S)^2`` for one mouth.

    Changing b alone bends the join: ``r'`` jumps, and ``(3/16) R phi^2`` has a delta there.
    """
    b, S = handle_geometry(a)
    return 9.0 / 8.0 * b * math.sin(a) / S


def breathing_couplings(a: float, background: str, *, cutoff: float = 4.0,
                        refine: int = 1, order: int = 12) -> Tuple[np.ndarray, np.ndarray]:
    """``(omega, h)`` for the k = 0 modes that the breathing throat couples to."""
    b, S = handle_geometry(a)
    omega_max = cutoff / b
    K, M = _assemble_handle(a, 0, omega_max, False, refine, order)[:2]
    x, w = np.polynomial.legendre.leggauss(order + 8)
    nodes = np.cos(math.pi * np.arange(order, -1, -1) / order)
    inverse = np.linalg.inv(np.polynomial.legendre.legvander(nodes, order))
    slope = np.polynomial.legendre.legval(
        x, np.polynomial.legendre.legder(np.eye(order + 1), axis=0)).T @ inverse
    edges = _segments(a, False, omega_max, refine)[0][0]
    load, start = np.zeros(len(K)), 0
    for left, right in zip(edges[:-1], edges[1:]):
        if background == "flux":
            s = b * np.sinh(left + (right - left) / 2.0 * (x + 1.0))
            load[start:start + order + 1] -= slope.T @ (
                w * breathing_coefficient(a, s) / (s * s + b * b) ** 1.5)
        start += order
    at_mouth = math.cos(a) / b ** 2 if background == "flux" else 1.0
    load[start] += mouth_shell(a) * at_mouth
    keep = slice(0, None) if background == "uniform" else slice(1, -1)
    values, vectors = eigh(M[keep, keep], K[keep, keep], subset_by_value=(omega_max ** -2, np.inf))
    order_up = np.argsort(-values)
    values, vectors = values[order_up], vectors[:, order_up]
    # Both halves contribute equally; modes are normalised over the whole circle.
    return 1.0 / np.sqrt(values), 2.0 * load[keep] @ vectors / np.sqrt(2.0 * values)


def couplings_by_finite_difference(a: float, background: str, step: float = 1e-4):
    """``(numerical, analytic)`` value of ``<h, v>`` on half the neck for a test field v.

    Checks ``breathing_coefficient`` and ``mouth_shell`` against dU/db at fixed s/S.
    """
    b, S = handle_geometry(a)
    mouth = math.sin(a)
    x, w = np.polynomial.legendre.leggauss(60)
    edges = np.sinh(np.linspace(0.0, math.asinh(S / b), 25)) * b / S
    points = np.concatenate([(hi - lo) / 2 * (x + 1) + lo for lo, hi in zip(edges, edges[1:])])
    weights = np.concatenate([(hi - lo) / 2 * w for lo, hi in zip(edges, edges[1:])])
    test, slope = math.tanh(3.0) + 0.3, 3.0 / np.cosh(3.0 * points) ** 2 + 0.3
    if background == "flux":
        ground, at_mouth = S / (S * S * points ** 2 + b * b) ** 1.5, math.cos(a) / b ** 2
    else:
        ground, at_mouth = np.zeros_like(points), 1.0

    def energy(radius):
        half = math.sqrt(mouth ** 2 - radius ** 2)
        r3 = (half ** 2 * points ** 2 + radius ** 2) ** 1.5
        shell = 9.0 / 8.0 * (math.cos(a) - half / mouth) * mouth ** 2
        return weights @ (r3 / half * ground * slope) - shell * at_mouth * test
    numerical = -(energy(b * (1 + step)) - energy(b * (1 - step))) / (2 * b * step)
    analytic = (-weights @ (breathing_coefficient(a, S * points) / S * ground * slope)
                + mouth_shell(a) * at_mouth * test)
    return numerical, analytic


def pulsed_contacts(omega, coupling, duration: float, *, parity=None, detector_frequency=1.5,
                    angle: float = math.pi / 4, steps: int = 20, reach: float = 5.0,
                    counterterm: float = 1.0, spacing: float = math.pi):
    """``(S, v)`` for contacts around t = 0, spacing, 2 spacing with Gaussian time profile.

    Strengths are those of ``three_contact_matrix``, referred to the vector ``v`` that the
    pulse passes, ``h_j/sqrt(omega_j) * exp(-(omega_j duration)^2/2)``.  ``parity`` moves the
    middle contact to -x; None leaves the detector where it is.

    While the coupling is on, fast modes follow the detector and lower its stiffness by
    ``sum h_j^2/omega_j^2``.  The multiplier ``counterterm`` (True = 1, False = 0)
    scales the restoring stiffness. At 1 it cancels the static softening. A finite
    contact has a frequency-dependent response (see docs/phase_width.md).
    """
    if not math.isfinite(counterterm) or counterterm < 0:
        raise ValueError("counterterm multiplier must be finite and nonnegative")
    omega = np.asarray(omega, float)
    w = np.r_[omega, detector_frequency]
    n = len(w)
    bare = coupling / np.sqrt(omega)
    passed = bare * np.exp(-(omega * duration) ** 2 / 2.0)
    size = np.linalg.norm(passed)
    grid = np.linspace(-reach, reach, int(2 * reach * steps) + 1) * duration
    dt = grid[1] - grid[0]
    shape = np.exp(-(grid / duration) ** 2 / 2.0) * dt / (duration * math.sqrt(2 * math.pi))
    S = np.eye(2 * n)

    def rotate(S, t):
        c, s = np.cos(w * t)[:, None], np.sin(w * t)[:, None]
        return np.vstack([c * S[:n] + s * S[n:], -s * S[:n] + c * S[n:]])

    S = rotate(S, grid[0])                                    # states are given at t = 0
    for index, strength in enumerate((math.tan(angle / 2), math.sin(angle), math.tan(angle / 2))):
        sign = parity if parity is not None and index == 1 else 1.0
        u = np.r_[sign * bare / size, 0.0]
        pull = counterterm * float(np.sum(u[:-1] ** 2 / omega))
        for step, weight in enumerate(shape):
            if step:
                S = rotate(S, dt)
            field, detector = u @ S[:n], S[n - 1].copy()
            S[n:] -= strength * weight * np.outer(u, detector)
            S[2 * n - 1] -= pull * (strength * weight) ** 2 / dt * detector
            S[2 * n - 1] -= strength * weight * field
        S = rotate(S, spacing - 2 * reach * duration)
    return S, passed / size


def score(S: np.ndarray, v: np.ndarray, angle: float = math.pi / 4) -> Tuple[float, float]:
    """``(response error, action balance)`` against the one-particle vector v."""
    ones = np.ones(len(v))
    return response_error(S, ones, v, angle), action_balance(S)
