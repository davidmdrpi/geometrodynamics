"""Equator-even m=1 Alice eigenmodes in the receiver proper frame."""

from dataclasses import replace

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

from .reciprocal_storage import OUT as PARENT
from .reciprocal_storage import Design, SplitPorts, cycle, orbit, wave

OUT = PARENT.parent / "20261212_handle_receiver"


def sector(angle, dirichlet, panels=1024, count=1):
    """Conformal mass-lumped string on [0,2L], N at x=0. Return rim traces."""
    L = -np.log(np.tan(angle / 2))
    x = np.linspace(0, 2 * L, 2 * panels + 1)
    dx = L / panels
    radius = np.where(x <= L, 1 / np.cosh(x), np.sin(angle) ** 2 * np.cosh(2 * L - x))
    weight = np.ones_like(x)
    weight[[0, -1]] = 0.5
    mass = weight * dx * radius**2
    K = weight * (2 / dx + dx)
    if dirichlet:
        mass = mass[:-1]
        K = K[:-1]
    lam, v = eigh_tridiagonal(
        K / mass,
        -1 / (dx * np.sqrt(mass[1:] * mass[:-1])),
        select="i",
        select_range=(0, count - 1),
    )
    return np.sqrt(lam), abs(v[panels]) / np.sqrt(mass[panels])


def aperture(n=1024):
    def mismatch(a):
        return sector(a, True, n)[0][0] - 3 * sector(a, False, n)[0][0]

    return brentq(mismatch, 1.1, 1.45, xtol=1e-10)


def soft_line(row):
    """Kinematic frequency, exactly as in the #402 control."""
    exp = cycle.expansion(row["launch"], row["d"], row["birth"])
    pre = cycle.contracting(exp[-1], row["launch"][2], row["d"], wave.K)[0].b
    eta = row["closure"]["reunion"]
    return 111 * (cycle.H(eta, pre.p, pre.m) + pre.p) / (cycle.scale(eta) ** 2 * pre.m)


def modes(a, panels=1024, count=1):
    n, d = [sector(a, bc, panels, count) for bc in (False, True)]
    return tuple(np.column_stack((x, y)).ravel() for x, y in zip(n, d))


def matrix(omega, port):
    l, h = port / np.linalg.norm(port)
    rot = np.array([[l, h], [-h, l]])
    return (rot * omega) @ rot.T


def geometry(panels=1024):
    angle = aperture(panels)
    omega, port = modes(angle, panels)
    scale = omega.mean() / soft_line(orbit(0.802))
    return angle, scale, omega / scale, port


def design(M, base=Design()):
    return replace(base, bright=M[0, 0], store=M[1, 1], mix=M[0, 1])


def ceiling(j, width=0.08):
    """Largest eigenvalue of the angular concentration operator."""
    K = (width / np.pi) * np.sinc((j[:, None] - j[None, :]) * width / np.pi)
    return np.linalg.eigvalsh(K)[-1]


def localized():
    """Lower line on resonance at design speed. Constant, fitted port laws."""
    _, _, w, u = geometry()
    return design(
        matrix(2 * w, u),
        SplitPorts(
            source=97.4,
            convert=26.2,
            catch=4.57,
            hard_shift=-21,
            soft_shift=0.4,
            hard_width=21.6,
            soft_width=17,
            bias=38.4,
            catch_bias=4.9,
            source_bias=24.2,
            converter_soft_bias=-7.6,
            converter_hard_width=17,
            converter_soft_width=24,
            soft_span=80,
        ),
    )


def lower_line(base):
    """Project onto the low normal mode, preserving its matrix element."""
    frequencies, v = np.linalg.eigh(base.receiver())
    return replace(base, bright=frequencies[0], mix=0, catch=base.catch * abs(v[0, 0]))
