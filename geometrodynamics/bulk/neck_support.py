"""What can hold the neck open? Supports that follow from an action, and how each answers to a push along the handle.

Results: docs/neck_support.md.

Passages. After the net energy Q has passed the neck, the clocks at its two ends run at different rates. The ``lag`` is
the fraction by which the clock runs slower at the end where the energy came out, in units of ``gravity Q / b^2`` with
``gravity = r^2 / energy``. If it is positive, light on the same way gains energy at the neck, and two beams run apart.

Shape. The empty neck held by a brane and a radial flux, between b = 1 and flat space, with

    -f dt^2 + dr^2 / f + r^2 dOmega_3^2,   f = 1 - m / r^2 + flux / r^4,   m = (1 + 3 flux) / 2.

The brane of pure tension sits at r = 1, where f = g with g = r f' / 2. All perturbations grow as exp(s t).
"""

from __future__ import annotations

import math
from typing import Dict

import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq

from geometrodynamics.waves.light_beams import KALUZA_KLEIN

ACROSS = math.pi / 2                     # int ds / rho^3 over the neck rho'^2 = 1 - (b / rho)^4, times b^2


def scalar_lag() -> float:
    """A static massless scalar has R_tt = 0, whatever the sign of its energy. So rho^3 N' is the same everywhere."""
    return ACROSS


def fluid_response(sound2: float, end: float = 20.0) -> Dict[str, float]:
    """A neutral fluid of negative density and a source-free radial flux, in the neck rho'^2 = 1 - (b / rho)^4.

    At rest the fluid has no pressure and twice the flux's energy density with the other sign. Every element keeps its
    own density at rest, and dp = sound2 de for it. ``xi`` is its displacement, held to zero at the proper distance
    s = ``end`` from the centre, nu the change of ln N and alpha that of the length along s. With b = 1 and
    e = 6 / rho^6 for the size of the density:

        p' = e nu',   xi' = p / (sound2 e) - alpha - 3 rho' xi / rho,
        (rho^3 nu')' = rho^3 (2 p / sound2 - 2 xi 36 rho' / rho^7 + 4 p) / 3,
        6 rho'^2 alpha = 3 rho rho' nu' - rho^2 p.

    ``slide`` is where the centre goes, in units of ``gravity Q / b``. Einstein's ts equation, which is not used here,
    requires 1/4.
    """
    def rates(s, y):
        rho, turn = y[0], y[1]
        out = [turn, 2 / rho ** 5]
        for flow, p, xi in (y[2:5], y[5:8]):
            slope, e = flow / rho ** 3, 6 / rho ** 6
            alpha = (3 * turn * slope / rho - p) * rho ** 2 / (6 * turn ** 2) if s > 2e-3 else 0.0
            density = p / sound2 - 36 * turn / rho ** 7 * xi
            out += [rho ** 3 * (2 * density + 4 * p) / 3, e * slope, p / (sound2 * e) - alpha - 3 * turn * xi / rho]
        return out
    s0 = 1e-3
    start = [1 + s0 ** 2, 2 * s0, 1.0, 6 * s0, 0.0, 0.0, 0.0, 1.0]
    run = solve_ivp(rates, (s0, end), start, method="LSODA", rtol=1e-10, atol=1e-13, dense_output=True)
    s = np.linspace(s0, end, 200001)
    y = run.sol(s)
    one, other = y[7, -1], -y[4, -1]                      # xi = 0 at the end
    flow = one * y[2] + other * y[5]
    nu = trapezoid(flow / y[0] ** 3, s) + flow[0] * s0
    return dict(lag=float(2 * nu / flow[-1]), slide=float(-other / flow[-1]), at_centre=float(flow[0] / flow[-1]))


def brane_lag(flux: float) -> float:
    """A brane of negative tension and a radial flux: 1 / f at the brane, which hardly moves."""
    return 2 / (1 - flux)


def push_over_pull(lag: float) -> float:
    """The number k of light_beams.md, for the neck rho'^2 = 1 - (b / rho)^4."""
    return 1 - lag / (2 * ACROSS)


def runaway(lag: float, light: float, period: float = math.pi, gravity: float = KALUZA_KLEIN) -> float:
    """Growth per time of a difference between two beams, each with the energy ``light * b^2`` per optical length."""
    x = 2 * light * gravity * lag
    return brentq(lambda s: s * math.tanh(s * period / 2) - x, 0, x + 1 / period + 1) if x > 0 else 0.0


def hole(r, flux: float):
    """f and g = r f' / 2."""
    m = (1 + 3 * flux) / 2
    return 1 - m / r ** 2 + flux / r ** 4, m / r ** 2 - 2 * flux / r ** 4


def scalar_rates(r, y, s, flux: float, k: int):
    """d/dr of ``y = (A, B, K, W, W')`` for a harmonic Y of S^3 with the eigenvalue k (k + 2).

    The metric changes by ``(-f A dt^2 + 2 B dt dr + C dr^2 / f + r^2 K dOmega^2) Y`` with C = -A - K, and the
    three-form's potential by W times the dual of dY. For k >= 2 this fixes the coordinates.
    """
    f, g = hole(r, flux)
    A, B, K, W, V = y
    q, n = math.sqrt(flux), k * (k + 2)
    return np.array([
        ((f - 2 * g) * A + (2 * f - 3 * g) * K) / (f * r) - (2 * f * n + 3 * (r * s) ** 2) / (3 * f * r * r * s) * B
        - 12 * q / r ** 4 * V,
        (K - A) * s / f - (f + 2 * g) / (f * r) * B + 12 * q * s / (f * r ** 4) * W,
        -A / r + n / (3 * r * r * s) * B - (2 * f - g) / (f * r) * K,
        V,
        2 * q / (f * r * r) * K + (f * n + (r * s) ** 2) / (f * r) ** 2 * W + (f - 2 * g) / (f * r) * V])


def scalar_constraint(r, s, flux: float, k: int):
    """The row c with ``c @ y = 0``."""
    f, g = hole(r, flux)
    q, n = math.sqrt(flux), k * (k + 2)
    size = np.ones_like(s)
    return np.array([
        -(3 * f - 3 * g - n) / 6 * size, -(g * n + 3 * (r * s) ** 2) / (6 * r * s),
        (3 * f * g + 2 * f * n + 18 * f * flux / r ** 4 - 6 * f - 3 * g * g + 3 * (r * s) ** 2) / (6 * f),
        2 * n * q / r ** 4 * size, 6 * f * q / r ** 3 * size])


def vector_rates(r, y, s, flux: float, l: int):
    """d/dr of ``y = (T, S, a, a')`` for a divergence-free vector harmonic v of S^3.

    Its Laplacian is ``(2 - (l + 1)^2) v``, and l = 1 are the rotations. The metric changes by ``2 (T dt + S dr) v`` and
    the potential dual to the three-form's by ``a v``.
    """
    f, g = hole(r, flux)
    T, S, a, da = y
    q, n = math.sqrt(flux), (l + 1) ** 2
    return np.array([
        ((n - 4) * f / (r * r * s) + s) * S + 2 / r * T - 12 * q / r ** 3 * a,
        s / f ** 2 * T - (f + 2 * g) / (f * r) * S,
        da,
        (s * s / f ** 2 + n / (r * r * f) + 12 * flux / (r ** 6 * f)) * a - (f + 2 * g) / (f * r) * da
        - q * (n - 4) / (r ** 5 * s) * S])


def at_the_neck(s, flux: float, index: int, kind: str = "mirror", far: float = 14.0) -> np.ndarray:
    """A function of s that vanishes when a mode exp(s t) radiates outward and meets the conditions at the neck.

    ``kind``: "mirror" and "antipodal" for scalar harmonics with k = ``index``, "vector" for vector harmonics on the
    mirror neck. Both solutions that go outward start at r = ``far``, and the factor exp(s (far - r)) is taken out.
    Their scale is chosen so that the result has no poles for Re s > 0.

    Only k >= 2. For k = 1 the neck can also drift as a whole.

    - Mirror. The junction condition of the brane leaves B = 0 and W' = 0.
    - Antipodal neck, odd k. The perturbation has opposite signs on the two sides of the brane. The junction condition
      then holds by itself, and a brane that bends has to see the same metric from both sides: A = K and W = 0.
    - Vector harmonics on the mirror neck: S = 0 and a = 0.
    """
    s = np.atleast_1d(np.asarray(s, dtype=complex))
    zero, one = np.zeros_like(s), np.ones_like(s)
    if kind == "vector":
        f, g = hole(far, flux)
        first = np.array([f * f * ((f + 2 * g) / (s * f * far) - 1), one, zero, zero])
        starts, rates, size = np.stack([first, np.array([zero, zero, one, -s])], axis=1), vector_rates, 4
    else:
        c = scalar_constraint(far, s, flux, index)
        # K' = -s K and W' = -s W with (K, W) = (1, 0) and (0, 1); A and B follow from K' and the constraint
        shift = [scalar_rates(far, np.array([a * one for a in unit]), s, flux, index)[2] for unit in np.eye(5)]
        det = shift[0] * c[1] - shift[1] * c[0]
        starts = []
        for K, W in ((1, 0), (0, 1)):
            right = -K * (s + shift[2]), -(K * c[2] + W * c[3] - s * W * c[4])
            A, B = (right[0] * c[1] - shift[1] * right[1]) / det, (shift[0] * right[1] - right[0] * c[0]) / det
            starts.append(np.array([A, B, K * one, W * one, -s * W]))
        starts, rates, size = np.stack(starts, axis=1), scalar_rates, 5
        starts = starts / np.linalg.norm(starts, axis=0)
        starts[:, 0] *= det
    shape = (size, 2, len(s))

    def inward(r, y):
        y = y.reshape(shape)
        return (rates(r, y, s, flux, index) + s * y).ravel()
    y = solve_ivp(inward, (far, 1.0), starts.ravel(), method="DOP853", rtol=1e-9, atol=1e-30).y[:, -1].reshape(shape)
    one, other = (y[0] - y[2], y[3]) if kind == "antipodal" else (y[1], y[2 if kind == "vector" else 4])
    return one[0] * other[1] - one[1] * other[0]


def growing_modes(flux: float, index: int, kind: str = "mirror", *, margin: float = 0.005, far: float = 14.0) -> float:
    """How many modes grow faster than exp(margin t / b), from the winding of ``at_the_neck`` around that region.

    A whole number up to rounding. A mode that oscillates while it grows counts twice, with its complex conjugate.
    """
    across, up = index + 2.0, 1.2 * (index + 2)
    corners = np.array([across, across + 1j * up, margin + 1j * up, margin])
    total = 0.0
    for start, stop in zip(corners[:-1], corners[1:]):
        t = np.linspace(0, 1, max(9, int(12 * abs(stop - start))))
        values = at_the_neck(start + (stop - start) * t, flux, index, kind, far)
        for _ in range(12):
            coarse = np.flatnonzero(np.abs(np.angle(values[1:] / values[:-1])) > 0.5)
            if not len(coarse):
                break
            between = (t[coarse] + t[coarse + 1]) / 2
            new = at_the_neck(start + (stop - start) * between, flux, index, kind, far)
            t, values = np.insert(t, coarse + 1, between), np.insert(values, coarse + 1, new)
        total += float(np.sum(np.angle(values[1:] / values[:-1])))
    return total / math.pi


def bending_mode(flux: float, k: int, *, far: float = 14.0) -> complex:
    """The growing mode of the antipodal neck for odd k >= 3, per b: growth + i frequency."""
    grid = (np.linspace(0.01, 0.15, 8)[:, None] + 1j * np.linspace(0.3, 0.75, 46) * (k + 0.5)).ravel()
    s = grid[np.argmin(np.abs(at_the_neck(grid, flux, k, "antipodal", far)))]
    step = 1e-3
    for _ in range(40):
        here, there = at_the_neck([s, s + step], flux, k, "antipodal", far)
        change = -here * step / (there - here)
        s, step = s + change, change if abs(change) > 1e-7 else 1e-7
        if abs(change) < 1e-10:
            break
    return complex(s)
