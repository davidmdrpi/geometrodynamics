"""Which closed 4D spaces allow a positive static conformal field?

Numerical companion to ``docs/antipodal_geometry_selection.md``. The statements
are proved there; this module supplies the couplings, the bound and three
families of static metrics on which the lowest mode can be computed.

A static 5D metric is ``-N(x)^2 dt^2 + h`` on ``R x M`` with ``M`` closed and
four-dimensional. Modes ``phi(x) exp(-i omega t)`` of the 5D conformally
coupled scalar are eigenfunctions, with eigenvalue ``omega^2``, of

    L_g = -Laplacian_g + (3/16) R_g,      g = h / N^2   (the optical metric).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Sequence, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_gegenbauer

from .antipodal_complex_structure import (_assemble_handle, handle_spectrum,
                                          transport_eigenvalue)

FourierSeries = Sequence[Tuple[int, float, float]]


def conformal_coupling(dimension: int) -> Fraction:
    """Conformal coupling ``(D-2)/(4(D-1))`` in ``dimension`` dimensions."""
    if dimension < 2:
        raise ValueError("dimension must be at least 2")
    return Fraction(dimension - 2, 4 * (dimension - 1))


def frequency_bound(yamabe: float, volume: float) -> float:
    """Upper bound ``(3/16) Y / sqrt(volume)`` on the lowest ``omega^2``.

    ``yamabe`` is the Yamabe invariant of the closed 4-manifold, or the constant
    of the conformal class; ``volume`` is the optical volume. The bound needs
    ``yamabe <= 0``. For positive values it is false, so it is refused.
    """
    if yamabe > 0:
        raise ValueError("the bound holds only for a non-positive Yamabe constant")
    if volume <= 0:
        raise ValueError("volume must be positive")
    return float(conformal_coupling(5)) * yamabe / np.sqrt(volume)


def _series(terms: FourierSeries, x: np.ndarray):
    """Value and first two derivatives of ``sum A cos(k x + phase)``."""
    f = np.zeros((3, x.size))
    for k, amplitude, phase in terms:
        c, s = np.cos(k * x + phase), np.sin(k * x + phase)
        f += amplitude * np.array([c, -k * s, -k * k * c])
    return f


def torus_lowest_mode(log_scales: Sequence[FourierSeries], log_lapse: FourierSeries = (),
                      *, coupling: float = 3 / 16, modes: int = 40,
                      ) -> Tuple[float, float]:
    """Lowest ``omega^2`` and optical volume for a static metric on ``R x T^4``.

    The metric is ``-N^2 dt^2 + dx^2 + sum_i a_i(x)^2 dy_i^2``, all periods
    ``2 pi``. The 5D equation is solved directly, with the 5D scalar curvature
    ``R_h - 2 Laplacian_h(N) / N`` and without passing to the optical metric.
    The ground state is unique, hence depends on ``x`` alone.
    """
    if len(log_scales) != 3:
        raise ValueError("three scale factors are required")
    n = 16 * modes
    x = 2 * np.pi * np.arange(n) / n
    logs = [_series(terms, x) for terms in log_scales]
    lapse = _series(log_lapse, x)
    hubble = np.array([f[1] for f in logs])
    total = hubble.sum(axis=0)
    curvature = (-2 * sum(f[2] for f in logs) - total**2 - (hubble**2).sum(axis=0)
                 - 2 * (lapse[2] + lapse[1]**2 + total * lapse[1]))
    measure = np.exp(sum(f[0] for f in logs))
    N = np.exp(lapse[0])
    k = np.arange(1, modes + 1)[:, None]
    basis = np.vstack([np.ones((1, n)), np.cos(k * x), np.sin(k * x)])
    slope = np.vstack([np.zeros((1, n)), -k * np.sin(k * x), k * np.cos(k * x)])
    form = (slope * (N * measure)) @ slope.T
    form += (basis * (coupling * curvature * N * measure)) @ basis.T
    norm = (basis * (measure / N)) @ basis.T
    volume = (2 * np.pi)**4 * float(np.mean(measure / N**4))
    return float(eigh(form, norm, eigvals_only=True, subset_by_index=[0, 0])[0]), volume


def sphere_lowest_mode(amplitude: float, wavenumber: int, *, levels: int = 80) -> float:
    """Lowest ``omega^2`` for optical metric ``exp(2 eta) g_round`` on ``S^4``.

    ``eta = amplitude cos(wavenumber chi)``. In terms of ``v = exp(eta) u`` the
    form is ``|dv|^2 + v dv.d(eta)/4 - v^2 |d eta|^2 / 8 + 9 v^2 / 4``.
    """
    z, weight = np.polynomial.legendre.leggauss(4 * levels + 8 * wavenumber)
    weight = weight * (1 - z * z)
    chi, sine = np.arccos(z), np.sqrt(1 - z * z)
    eta = amplitude * np.cos(wavenumber * chi)
    d_eta = -amplitude * wavenumber * np.sin(wavenumber * chi)
    basis = np.array([eval_gegenbauer(l, 1.5, z) for l in range(levels)])
    slope = np.array([np.zeros_like(z)] + [-3 * sine * eval_gegenbauer(l - 1, 2.5, z)
                                           for l in range(1, levels)])
    scale = np.sqrt((basis**2 * weight).sum(axis=1))[:, None]
    basis, slope = basis / scale, slope / scale
    cross = (basis * (weight * d_eta / 8)) @ slope.T
    form = (slope * weight) @ slope.T + cross + cross.T
    form += (basis * (weight * (9 / 4 - d_eta**2 / 8))) @ basis.T
    norm = (basis * (weight * np.exp(2 * eta))) @ basis.T
    return float(eigh(form, norm, eigvals_only=True, subset_by_index=[0, 0])[0])


def hyperbolic_product_example(genus: int = 2) -> Tuple[float, float, float]:
    """``(omega_0^2, Yamabe invariant, volume)`` for a product of two surfaces.

    Both factors have curvature ``-1`` and the given genus. The metric is
    Kaehler-Einstein, so its class attains the Yamabe invariant
    ``-4 pi sqrt(2 c_1^2)`` (LeBrun). The bound is an equality here.
    """
    if genus < 2:
        raise ValueError("genus must be at least 2")
    euler = 2 - 2 * genus
    volume = (2 * np.pi * euler)**2
    yamabe = -4 * np.pi * np.sqrt(2 * (2 * euler**2))
    return float(conformal_coupling(5)) * (-4.0), float(yamabe), float(volume)


def one_handle_product(length: float, omega_max: float) -> Tuple[np.ndarray, ...]:
    """``(omega, defect, multiplicity)`` for S^1 of the given length times unit S^3.

    A smooth closed space with one handle. P is half a turn of the circle and the
    antipode of S^3. The defect is the distance of the half-period phase from i.
    """
    if not length > 0 or not omega_max > 0:
        raise ValueError("length and omega_max must be positive")
    top = int(omega_max * length / (2 * np.pi)) + 1
    n = np.arange(-top, top + 1)[:, None]
    k = np.arange(int(omega_max) + 1)[None, :]
    # k(k+2) + (3/16) * 6 on S^3
    omega = np.sqrt((2 * np.pi * n / length) ** 2 + (k + 1.0) ** 2 + 0.125)
    parity = 1 - 2 * ((n + k) % 2)
    defect = np.abs(parity * np.exp(-1j * np.pi * omega) - 1j)
    keep = omega < omega_max
    return omega[keep], defect[keep], np.broadcast_to((k + 1.0) ** 2, omega.shape)[keep]


def mouth_filter(a: float, omega_max: float, refine: int = 1) -> Tuple[np.ndarray, ...]:
    """``(omega, defect, multiplicity, impact, k, reflection)`` for BAM's handle.

    One row per radial mode of each S^3 harmonic k. A row stands for
    ``multiplicity = (k+1)^2`` states. ``impact`` is (k+1)/(omega sin a), a ray
    estimate: rays below one reach the mouth, but waves have no sharp edge.
    ``reflection`` is +1 for modes even across the neck and -1 for odd ones.
    """
    if not (np.isfinite(omega_max) and omega_max > 0):
        raise ValueError("omega_max must be finite and positive")
    rows = [(omega, abs(transport_eigenvalue(omega, parity) - 1j), (k + 1) ** 2,
             (k + 1) / (omega * np.sin(a)), k, parity * (-1) ** k)
            for k in range(int(omega_max) + 1)
            for omega, parity in handle_spectrum(a, k, omega_max=omega_max, refine=refine)]
    return tuple(np.array(rows, dtype=float).reshape(-1, 6).T)


def neck_shares(a: float, k: int, reflection: int, omega_max: float,
                refine: int = 1) -> Tuple[np.ndarray, np.ndarray]:
    """Frequencies and the neck's share of each mode's field mass norm."""
    if reflection not in (1, -1):
        raise ValueError("reflection must be 1 or -1")
    if not (np.isfinite(omega_max) and omega_max > 0):
        raise ValueError("omega_max must be finite and positive")
    stiff, mass, _, _, _, neck = _assemble_handle(a, k, omega_max, False, refine, 12)
    keep = slice(0, None) if reflection == 1 else slice(1, -1)
    values, vectors = eigh(mass[keep, keep], stiff[keep, keep],
                           subset_by_value=(omega_max ** -2, np.inf))
    share = np.einsum("im,ij,jm->m", vectors, neck[keep, keep], vectors) / values
    order = np.argsort(-values)
    return 1 / np.sqrt(values[order]), share[order]
