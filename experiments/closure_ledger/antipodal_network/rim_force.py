"""Line traction on the symmetry-reduced handle at its physical rim."""

from functools import lru_cache

import numpy as np

from . import handle_receiver as h
from .reciprocal_storage import Rim

OUT = h.OUT.parent / "20261212_rim_force"


def green(angle=1.0):
    """Static compliance at the rim for unit line load, N and D waists."""
    L = -np.log(np.tan(angle / 2))
    return np.array([0.5 / np.tanh(L), 0.5 * np.tanh(2 * L)])


@lru_cache
def calibration(static=False):
    """Compute once on #406's design grid. Neither number depends on the cutoff."""
    d = h.balanced()
    nu, u = h.modes(1.0)
    length = nu.mean() / h.soft_line(h.orbit(0.802))
    if static:
        target = d.catch**2 * np.linalg.inv(d.receiver())[0, 0]
        strength = np.sqrt(target / (length * green().sum()))
    else:
        strength = d.catch / np.linalg.norm(u / np.sqrt(nu))
    return length, strength


@lru_cache(maxsize=8)
def spectrum(count, panels):
    return h.modes(1.0, panels=panels, count=count)


def force(count, panels=2048, *, static=False, real_force=False):
    length, strength = calibration(static)
    nu, u = spectrum(count, panels)
    return Rim(nu / length, strength * u / np.sqrt(nu), real_force)


def compliance(rim):
    return (rim.g**2 / rim.omega).reshape(-1, 2).sum(axis=0)


def transfer(laplace, angle=1.0):
    """Independent unit rim load at real nonnegative Laplace parameter.

    Integrate inwards from both ends. The compliance is the inverse sum
    of their outward logarithmic derivatives at the join.
    """
    from scipy.integrate import solve_ivp

    L = np.arctanh(np.cos(angle))

    def slope(initial, band):
        def ode(x, y):
            rho = 1 / np.cosh(x) if band else np.sin(angle) ** 2 * np.cosh(x)
            return y[1], (1 + (laplace * rho) ** 2) * y[0]

        sol = solve_ivp(ode, (0, L), initial, method="DOP853", rtol=1e-12, atol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        value, derivative = sol.y[:, -1]
        return derivative / value

    left = slope((1, 0), True)
    return 1 / (left + np.array([slope(state, False) for state in [(1, 0), (0, 1)]]))


def energy_margins():
    """Schur bound for the stronger, real quadrature contact."""
    from .reciprocal_storage import I, basis, cycle

    d = h.balanced()
    a = cycle.scale(5.29)
    rate = a * a * 0.93 / np.hypot(5.11, a * 0.93)
    hard = 904 + d.hard_shift - d.source**2 * I / (rate * 0.06)
    j, _, B, cut = basis(d)
    cost = abs(j[cut:]) - d.convert**2 / hard
    port = 1 / np.sum(B[1, cut:] ** 2 / cost)
    length, strength = calibration()
    C = length * strength**2 * green().sum()
    return rate, hard, cost.min(), port, port - 4 * C / rate
