"""A throat detector made of the gauge holonomy of a rigid handle.

The handle is frozen, so no metric variable moves. The detector is the static
gauge field ``A = theta(t) c ds / rho^3`` with ``c = 1 / loop integral of ds/rho^3``.
It is closed and co-closed, and theta is its integral around the handle loop.

A complex conformal scalar carries the charge. Its real part is a background
``phi_0`` with S^3 harmonic k, held by equal static sources at ``s = +-s_0``. Its
imaginary part ``chi`` is the field that is measured. To second order

    |D phi|^2 / 2  ->  theta <h, chi> + theta^2 D / 2,
    <h, chi> = -c loop integral of (phi_0 chi' - chi phi_0') ds,
    D = c^2 loop integral of phi_0^2 / rho^3 ds.

Both come from the same covariant derivative, so the counterterm D is not free.
An even background couples only to modes that are odd across the neck.
"""

from __future__ import annotations

import math
from typing import Dict, Optional, Tuple

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import cho_factor, cho_solve, eigh

from .antipodal_complex_structure import _segments, handle_geometry


def loop_constant(a: float) -> Tuple[float, float]:
    """``(c, share)``: the mode's constant and the part of its norm in the neck.

    The norm is ``2 pi^2 c``, so c is also the inertia of theta in those units.
    """
    b, S = handle_geometry(a)
    neck = 2 * S / (b * b * math.sin(a))
    outside = quad(lambda x: math.sin(x) ** -3, a, math.pi - a, epsabs=0, epsrel=1e-12)[0]
    return 1 / (neck + outside), neck / (neck + outside)


def detector_frequency(k: int) -> float:
    """The frequency below 7/2 that obeys the half-period rule for odd modes of harmonic k."""
    return 2.5 if k % 2 == 0 else 1.5


def _matrices(a: float, k: int, omega_max: float, refine: int, order: int):
    """Half-circle ``K, M``, ``G_ij = int psi_i psi_j' ds``, ``W = int psi psi / rho^3 ds`` and mouth node."""
    x, w = np.polynomial.legendre.leggauss(order + 8)
    nodes = np.cos(math.pi * np.arange(order, -1, -1) / order)
    inverse = np.linalg.inv(np.polynomial.legendre.legvander(nodes, order))
    shape = np.polynomial.legendre.legvander(x, order) @ inverse
    slope = np.polynomial.legendre.legval(
        x, np.polynomial.legendre.legder(np.eye(order + 1), axis=0)).T @ inverse
    pieces = _segments(a, False, omega_max, refine)
    size = sum(len(piece[0]) - 1 for piece in pieces) * order + 1
    K, M, G, W = (np.zeros((size, size)) for _ in range(4))
    start = mouth = 0
    for index, (edges, measure, radius, potential) in enumerate(pieces):
        for left, right in zip(edges[:-1], edges[1:]):
            half = (right - left) / 2
            y = left + half * (x + 1)
            ds, r = measure(y), radius(y)
            mass, block = w * half * ds * r ** 3, slice(start, start + order + 1)
            K[block, block] += (slope.T * (w / half / ds * r ** 3)) @ slope
            K[block, block] += (shape.T * (mass * (potential + k * (k + 2) / r ** 2))) @ shape
            M[block, block] += (shape.T * mass) @ shape
            G[block, block] += (shape.T * w) @ slope
            W[block, block] += (shape.T * (w * half * ds / r ** 3)) @ shape
            start += order
        if index == 0:
            mouth = start
    return K, M, G, W, mouth


def holonomy_channel(a: float, k: int, *, source: str = "mouth", omega_max: float,
                     refine: int = 1, order: int = 12, background_modes: bool = False) -> Dict:
    """Couplings of theta to the odd modes of harmonic k, for a unit static source.

    ``omega, h`` are the odd modes and their couplings. ``seagull`` is D and
    ``softening`` is ``<h, K^-1 h>`` over all modes. ``multiplier`` is the
    counterterm, in units of the softening by the modes kept. With
    ``background_modes`` the even modes of phi_0 are added:
    ``even, static, cross, square``.
    """
    if source not in ("mouth", "centre"):
        raise ValueError("source must be 'mouth' or 'centre'")
    c = loop_constant(a)[0]
    K, M, G, W, mouth = _matrices(a, k, omega_max, refine, order)
    load = np.zeros(len(K))
    load[mouth if source == "mouth" else 0] = 1.0 if source == "mouth" else 0.5
    phi = cho_solve(cho_factor(K), load)
    odd = slice(1, -1)
    # theta <h, chi> with both halves of the circle.
    couple = -2 * c * (G - G.T)              # row: background node, column: chi node
    h_nodes = (phi @ couple)[odd]
    inside = cho_factor(2 * K[odd, odd])
    seagull = 2 * c * c * phi @ W @ phi
    softening = h_nodes @ cho_solve(inside, h_nodes)
    window = dict(subset_by_value=(omega_max ** -2, np.inf))

    def modes(keep):
        values, vectors = eigh(M[keep, keep], K[keep, keep], **window)
        up = np.argsort(-values)
        return 1 / np.sqrt(values[up]), vectors[:, up] / np.sqrt(2 * values[up])

    omega, odd_vectors = modes(odd)
    h = h_nodes @ odd_vectors
    kept = float(np.sum((h / omega) ** 2))
    result = dict(omega=omega, h=h, seagull=float(seagull), softening=float(softening),
                  multiplier=1 + float(seagull - softening) / kept)
    if background_modes:
        even, vectors = modes(slice(0, None))
        rows = vectors.T @ couple[:, odd]
        result.update(even=even, static=2 * load @ vectors / even ** 2,
                      cross=rows @ odd_vectors,
                      # D minus the softening by the modes left out, as a quadratic form.
                      square=(2 * c * c * vectors.T @ W @ vectors
                              - rows @ cho_solve(inside, rows.T)
                              + (rows @ odd_vectors / omega ** 2) @ (rows @ odd_vectors).T),
                      mixed=(2 * c * c * phi @ W @ vectors
                             - h_nodes @ cho_solve(inside, rows.T)
                             + (h / omega ** 2) @ (rows @ odd_vectors).T))
    return result


def loop_stiffness(a: float, k: int) -> float:
    """Net static stiffness of theta, ``D - <h, K^-1 h>``, for a unit source at the neck centre.

    Independent of the finite elements: integrates the radial equation once round
    the loop. With monodromy trace T, ``G(theta) = G_1/(T - 2 cos theta)``.
    """
    b, S = handle_geometry(a)

    def rhs(radius, bulk):
        def f(x, y):
            r = radius(x)
            v = k * (k + 2) * r + bulk * r ** 3
            return [y[1] / r ** 3, v * y[0], y[3] / r ** 3, v * y[2]]
        return f
    options = dict(method="DOP853", rtol=1e-12, atol=1e-14)
    y = solve_ivp(rhs(lambda s: math.hypot(s, b), 0.0), (0, S), [1, 0, 0, b ** 3], **options).y[:, -1]
    y = solve_ivp(rhs(math.sin, 2.25), (a, math.pi / 2), y, **options).y[:, -1]
    even, even_flux, odd, odd_flux = y[0], y[1], y[2] / b ** 3, y[3] / b ** 3
    trace_minus_2 = 2 * (even * odd_flux + odd * even_flux) - 2
    return odd_flux / (2 * even_flux) / trace_minus_2


def radiating_contacts(channel: Dict, duration: float, frequency: float, *,
                       angle: float = math.pi / 4, steps: int = 20, reach: float = 5.0,
                       spacing: float = math.pi,
                       readout: Optional[float] = None) -> Tuple[np.ndarray, np.ndarray]:
    """``(S, v)`` when the source is pulsed and phi_0 obeys its own wave equation.

    The quasi-static contact is ``neck_launch.pulsed_contacts``. Here phi_0 also
    radiates, and what it leaves behind keeps acting on theta between and after
    the contacts, so the result depends on when the detector is read. ``readout`` is that
    time. None means ``3 spacing - reach duration``, the end point of the registered
    run, which moves with the truncation ``reach`` of the pulses.
    Even modes above the cutoff follow the source.
    """
    omega, h, even = channel["omega"], channel["h"], channel["even"]
    bare = h / np.sqrt(omega)
    passed = bare * np.exp(-(omega * duration) ** 2 / 2)
    size = np.linalg.norm(passed)
    w = np.r_[omega, frequency]
    n = len(w)
    strengths = (math.tan(angle / 2), math.sin(angle), math.tan(angle / 2))
    begin = -reach * duration
    end = 3 * spacing - reach * duration if readout is None else readout
    if end < 2 * spacing + reach * duration:
        raise ValueError("readout must come after the last contact")
    count = int(round((end - begin) / (duration / steps)))
    dt = (end - begin) / count
    times = begin + dt * np.arange(count)
    scaled = [(times - i * spacing) / duration for i in range(3)]
    height = 1 / (duration * math.sqrt(2 * math.pi) * size)
    pulse = height * sum(g * np.exp(-x ** 2 / 2) for g, x in zip(strengths, scaled))
    bend = height / duration ** 2 * sum(g * (x ** 2 - 1) * np.exp(-x ** 2 / 2)
                                        for g, x in zip(strengths, scaled))
    cos_w, sin_w = np.cos(w * dt)[:, None], np.sin(w * dt)[:, None]
    cos_e, sin_e = np.cos(even * dt), np.sin(even * dt)
    static, cross = channel["static"], channel["cross"] / np.sqrt(omega)
    square, mixed = channel["square"], channel["mixed"]
    # e is the deviation of each even mode from static * pulse: e'' + even^2 e = -static * pulse''.
    e, p = np.zeros_like(even), np.zeros_like(even)      # p = e_dot / even
    S = np.eye(2 * n)
    first_c, first_s = np.cos(w * begin)[:, None], np.sin(w * begin)[:, None]
    S = np.vstack([first_c * S[:n] + first_s * S[n:], -first_s * S[:n] + first_c * S[n:]])
    for step in range(count):
        p -= static * bend[step] * dt / even
        u = pulse[step] * bare + e @ cross
        pull = (pulse[step] ** 2 * (channel["multiplier"] * np.sum(bare ** 2 / omega))
                + 2 * pulse[step] * mixed @ e + e @ square @ e)
        field, detector = u @ S[:n - 1], S[n - 1].copy()
        S[n:2 * n - 1] -= dt * np.outer(u, detector)
        S[2 * n - 1] -= dt * (pull * detector + field)
        S = np.vstack([cos_w * S[:n] + sin_w * S[n:], -sin_w * S[:n] + cos_w * S[n:]])
        e, p = cos_e * e + sin_e * p, -sin_e * e + cos_e * p
    return S, passed / size


def mode_response(S: np.ndarray, v: np.ndarray) -> Tuple[float, float, float]:
    """``(size, antilinear, overlap)`` of the detector's final amplitude.

    The detector ends with ``sum_j A_j z_j + B_j conj(z_j)`` of the field amplitudes
    ``z = q + i p``. A reading of one-particle amplitudes has B = 0. Returned are
    ``|A|``, ``|B|/|A|`` and ``|<v, A>|/|A|`` for the unit target v.
    """
    m = len(S) // 2 - 1
    q, p = S[m], S[2 * m + 1]
    qq, qp, pq, pp = q[:m], q[m + 1:2 * m + 1], p[:m], p[m + 1:2 * m + 1]
    A, B = (qq + pp + 1j * (pq - qp)) / 2, (qq - pp + 1j * (pq + qp)) / 2
    size = float(np.linalg.norm(A))
    return size, float(np.linalg.norm(B)) / size, float(abs(A @ v)) / size


def turning_factor(omega, duration: float, frequency: float) -> np.ndarray:
    """What a weak Gaussian contact multiplies v by because the detector turns meanwhile.

    The pulse selects ``exp(-(omega - w_d)^2 tau^2 / 2)``; the target v uses
    ``exp(-omega^2 tau^2 / 2)``.
    """
    return np.exp((np.asarray(omega) * frequency - frequency ** 2 / 2) * duration ** 2)
