"""Can the throat itself be the antipodal detector?

``antipodal_detector`` supplies an oscillator that keeps its state for half a period between
contacts at x and -x.  Here the neck of the finite handle is asked to do that job.

* ``neck_resonance``: damped modes of the isolated neck with outgoing waves.  They give a
  decay timescale, not the time to clear the neck or what comes back on the closed handle.
* ``closed_return``: what is in the neck at later times on the closed handle.
* ``neck_packet_defect``: how well a disturbance that starts in the neck obeys the
  half-period rule on the closed handle.
* ``static_exchange``: an internal oscillator of given frequency, coupled at both mouths by
  a constant (not switched) coupling.

See ``docs/neck_detector.md``.
"""

from __future__ import annotations

import math
from typing import Callable, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq, newton

from .antipodal_complex_structure import _assemble_handle, _solve_handle, handle_geometry


def neck_potential(k: int) -> Callable:
    """Radial potential for ``r^(3/2) psi`` on ``ds^2 + (s^2 + 1) dOmega_3``, in units of b.

    ``((k+1)^2 - 1/4)/r^2 + (3/4)/r^4``: a single barrier with its top at the neck.
    """
    return lambda s: ((k + 1) ** 2 - 0.25) / (s * s + 1.0) + 0.75 / (s * s + 1.0) ** 2


def barrier_top_estimate(k: int) -> complex:
    """Leading WKB frequency (times b) at the top of the barrier."""
    top, curvature = (k + 1) ** 2 + 0.5, 2.0 * (k + 1) ** 2 + 2.5
    return complex(np.sqrt(top - 0.5j * math.sqrt(2.0 * curvature)))


def neck_resonance(potential: Callable, near: complex, *, theta: float = 0.9,
                   box: float = 60.0) -> complex:
    """Lowest (even) outgoing resonance, found from the starting value ``near``.

    The outgoing wave is integrated inwards along ``s = x exp(i theta)``, where it decays
    outwards, so errors in the starting slope die away.  The resonance has zero slope at
    the neck centre.
    """
    turn = np.exp(1j * theta)

    def centre_slope(w):
        def rhs(x, y):
            return [turn * y[1], turn * (potential(x * turn) - w * w) * y[0]]
        start = [1.0 + 0j, 1j * np.sqrt(w * w - potential(box * turn))]
        u, slope = solve_ivp(rhs, (box, 0.0), start, method="DOP853", rtol=1e-11,
                             atol=1e-13).y[:, -1]
        return slope / u
    return complex(newton(centre_slope, near, x1=near * (1 + 1e-3), tol=1e-11))


def neck_packet_defect(a: float, profile: Callable | None = None, *, cutoff: float = 6.0,
                       refine: int = 1) -> Tuple[float, float]:
    """``(defect, mean frequency * b)`` for a packet released at rest in the neck, k = 0.

    The default packet is the registered ``exp(-(s/b)^2)``.

    Defect: norm-weighted mean of ``|z - i|^2`` with ``z = P exp(-i pi omega)``.  It is 0 if the
    rule holds and 2 for random phases.  See ``phase_correlation`` for its meaning above 2.
    """
    b, _ = handle_geometry(a)
    modes = _solve_handle(a, 0, cutoff / b, False, refine, 12,
                          profile or gaussian_packet(a), region=0)
    omega, parity, overlap = (np.array(col, float) for col in zip(*modes))
    weight = omega * overlap ** 2
    return packet_defect(omega, parity, overlap), float(b * weight @ omega / weight.sum())


def transport_phases(a: float, scaled_frequencies) -> dict:
    """``{parity: [(omega b, z), ...]}`` for the k = 0 mode nearest each ``omega b``."""
    b, _ = handle_geometry(a)
    modes = _solve_handle(a, 0, (max(scaled_frequencies) + 0.5) / b, False, 1, 12)
    omega, parity = (np.array(col, float) for col in list(zip(*modes))[:2])
    out = {}
    for p in (1, -1):
        w = omega[parity == p]
        near = [w[np.argmin(np.abs(w * b - q))] for q in scaled_frequencies]
        out[p] = [(float(x * b), complex(p * np.exp(-1j * math.pi * x))) for x in near]
    return out


def packet_defect(omega, parity, overlap) -> float:
    """Norm-weighted mean of ``|z - i|^2`` for a field released from rest."""
    weight = omega * overlap ** 2
    z = parity * np.exp(-1j * math.pi * omega)
    return float(weight @ np.abs(z - 1j) ** 2 / weight.sum())


def phase_correlation(defect: float) -> float:
    """``1 - defect/2``, the norm-weighted mean of ``Im z``.

    It is 1 if the rule holds on this state.  Every ``|z| = 1``, so the one-particle norm
    itself is conserved; a negative value means that the candidate ``Omega(f, A f)`` is
    negative on this state, so A fails the positivity test for a complex structure.
    """
    return 1.0 - defect / 2.0


def closed_return(a: float, profile: Callable, times, *, cutoff: float = 8.0,
                  refine: int = 1) -> list:
    """``[(neck energy fraction, phi(t, 0)/phi(0, 0)), ...]`` on the closed handle.

    Starts at rest with ``phi = profile(s)`` in the neck, k = 0 and ``profile`` even.
    """
    b, _ = handle_geometry(a)
    K, M, near, _, K_neck, M_neck = _assemble_handle(a, 0, cutoff / b, False, refine, 12,
                                                     profile, 0)
    values, vectors = eigh(M, K, subset_by_value=((b / cutoff) ** 2, np.inf))
    omega = 1.0 / np.sqrt(values)
    vectors = vectors / np.sqrt(values)                       # now u M u = 1
    c = near @ vectors
    centre = vectors[0] @ c
    out = []
    for t in np.atleast_1d(times):
        q = vectors @ (c * np.cos(omega * t))
        v = -vectors @ (c * omega * np.sin(omega * t))
        out.append((float((q @ K_neck @ q + v @ M_neck @ v) / (q @ K @ q + v @ M @ v)),
                    float(q[0] / centre)))
    return out


def gaussian_packet(a: float) -> Callable:
    """The registered packet, ``exp(-(s/b)^2)``."""
    b, _ = handle_geometry(a)
    return lambda s: np.exp(-(s / b) ** 2)


def wide_packet(a: float) -> Callable:
    """A wider even packet that vanishes at the mouths; proposed in review of PR 417."""
    b, S = handle_geometry(a)
    return lambda s: np.exp(-(s / (3.0 * b)) ** 2) * (1.0 - (s / S) ** 2) ** 2


def static_exchange(omega: np.ndarray, coupling: np.ndarray, detector_frequency: float,
                    strength: float, times) -> np.ndarray:
    """Exact maps for a constant coupling ``-strength * q * sum_j coupling_j phi_j``.

    Same ordering and normalisation as ``antipodal_detector.exchange_matrix``.
    """
    w = np.r_[omega, detector_frequency]
    V = np.diag(w ** 2)
    V[-1, :-1] = V[:-1, -1] = -strength * coupling
    values, R = np.linalg.eigh(V)
    if values[0] <= 0:
        raise ValueError("coupling too strong: no stable equilibrium")
    root, scale = np.sqrt(values), np.sqrt(w)
    out = []
    for t in np.atleast_1d(times):
        c = (R * np.cos(root * t)) @ R.T
        s = (R * (np.sin(root * t) / root)) @ R.T
        d = (R * (-np.sin(root * t) * root)) @ R.T
        out.append(np.block([[scale[:, None] * c / scale, scale[:, None] * s * scale],
                             [d / scale[:, None] / scale, c / scale[:, None] * scale]]))
    return np.array(out)


def resonant_uptake(omega, coupling, level: int, detector_frequency: float,
                    rabi: float) -> float:
    """Largest phase-averaged action taken from mode ``level`` up to time pi/rabi.

    ``rabi`` is the exchange rate at resonance, ``strength * coupling_level /
    (2 omega_level)``; the exchange would then be complete at pi / (2 rabi).
    """
    strength = 2.0 * rabi * omega[level] / abs(coupling[level])
    times = np.linspace(0.0, math.pi / rabi, 1201)
    n = len(omega) + 1
    S = static_exchange(omega, coupling, detector_frequency, strength, times)
    rows = S[:, [n - 1, 2 * n - 1]][:, :, [level, n + level]]
    return float(np.max(np.sum(rows ** 2, axis=(1, 2)) / 2.0))


def detuning_half_width(omega, coupling, level: int, rabi: float) -> Tuple[float, float]:
    """``(centre, half width)`` in detector frequency where the uptake exceeds 1/2.

    Peak uptake in the finite window of ``resonant_uptake``.  The half width is close to
    twice ``rabi`` around a centre slightly shifted from the bare mode.
    """
    def excess(w):
        return resonant_uptake(omega, coupling, level, w, rabi) - 0.5
    centre = omega[level]
    low = brentq(excess, centre - 6 * rabi, centre, xtol=1e-3 * rabi)
    high = brentq(excess, centre, centre + 6 * rabi, xtol=1e-3 * rabi)
    return (low + high) / 2.0, (high - low) / 2.0
