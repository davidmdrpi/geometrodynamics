"""Half-period antipodal transport as the complex structure of a bulk field.

A classical real linear field theory becomes a one-particle quantum theory once it is
given a complex structure J on its solution space with

    J^2 = -1,   J commutes with time evolution,   Omega(f, J f) > 0,

where Omega is the classical symplectic form.  J supplies the ``i`` of the amplitudes
and Omega(f, Jf) their norm.  In textbook quantisation J is chosen by splitting
solutions into positive and negative frequencies.

On R x S^n the conformally coupled massless scalar has frequencies
``omega = l + (n-1)/2`` and the antipodal map P acts on degree l as ``(-1)^l``.  Let
U(t) be classical evolution and ``A = P U(pi)``: evolve for half a period, then read the
field at the antipode.  On a positive-frequency solution

    A = (-1)^l exp(-i pi (l + (n-1)/2)) = (-i)^(n-1)      for every l.

For n = 4, the spatial dimension of the BAM bulk, ``A = i``: antipodal transport *is*
the positive-energy complex structure.  For n = 3 it is only ``-1``.

What this does and does not supply is set out in ``docs/antipodal_complex_structure.md``.
In particular it does not fix the size of hbar, supply the Born rule or a detector,
or turn a classical field into many-particle quantum theory.

Units: sphere radius 1, c = 1.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, null_space
from scipy.optimize import brentq

CONFORMAL_COUPLING_S4 = 3.0 / 16.0


# -- the exact rule ------------------------------------------------------------

def conformal_frequency(ell: int, n: int) -> Fraction:
    """Frequency of degree ``ell`` for the conformal scalar on R x S^n."""
    if ell < 0 or n < 2:
        raise ValueError("need ell >= 0 and n >= 2")
    return Fraction(2 * ell + n - 1, 2)


def transport_phase(ell: int, n: int) -> complex:
    """Eigenvalue of A = P U(pi) on positive frequency, in exact quarter turns."""
    quarter_turns = 2 * ell - 2 * conformal_frequency(ell, n)
    if quarter_turns.denominator != 1:
        raise ArithmeticError("frequency is not a half-integer")
    return (1, 1j, -1, -1j)[int(quarter_turns) % 4]


# -- check that assumes no frequency -------------------------------------------

def finite_difference_transport(n: int, cells: int, *, antipode: bool = True,
                                potential: float | None = None
                                ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A on zonal data ``(phi, pi)`` from a second-order finite-volume Laplacian.

    Returns ``(A, Omega, chi)`` with volume-weighted data, so Omega is the standard
    form.  ``potential`` replaces the conformal value ``((n-1)/2)^2``.
    """
    h = math.pi / cells
    chi = (np.arange(cells) + 0.5) * h
    volume = np.sin(chi) ** (n - 1)
    face = np.sin(np.arange(1, cells) * h) ** (n - 1)
    root = np.sqrt(volume)
    off = -face / (h * h * root[1:] * root[:-1])
    diag = (np.r_[0.0, face] + np.r_[face, 0.0]) / (h * h * volume)
    diag += ((n - 1) / 2) ** 2 if potential is None else potential
    values, vectors = eigh(np.diag(diag) + np.diag(off, 1) + np.diag(off, -1))
    omega = np.sqrt(np.maximum(values, 0.0))
    cos = (vectors * np.cos(math.pi * omega)) @ vectors.T
    sin_over = (vectors * (math.pi * np.sinc(omega))) @ vectors.T
    sin_times = (vectors * (omega * np.sin(math.pi * omega))) @ vectors.T
    U = np.block([[cos, sin_over], [-sin_times, cos]])
    if antipode:
        flip = np.eye(cells)[::-1]
        U = np.block([[flip, np.zeros_like(flip)], [np.zeros_like(flip), flip]]) @ U
    zero, one = np.zeros((cells, cells)), np.eye(cells)
    return U, np.block([[zero, one], [-one, zero]]), chi


def smooth_data(chi: np.ndarray, n: int) -> np.ndarray:
    """Generic smooth data with both parities, volume weighted."""
    root = np.sin(chi) ** ((n - 1) / 2)
    phi = np.exp(-((chi - 1.0) / 0.35) ** 2)
    momentum = np.cos(chi) * np.exp(-((chi - 2.0) / 0.4) ** 2)
    return np.r_[phi * root, momentum * root]


# -- two-point functions in the bulk -------------------------------------------

def bulk_wightman_closed(t, chi, eps: float) -> np.ndarray:
    """Positive-frequency two-point function on R x S^4 at t - i eps (hbar = 1)."""
    chi = np.asarray(chi, dtype=float)
    tau = np.asarray(t, dtype=float) - 1j * eps
    norm = math.gamma(1.5) / (4.0 * math.pi ** 2.5)

    def factor(x):
        # (2i sin(x/2))^(-3/2) with 2i sin(x/2) = exp(ix/2)(1 - exp(-ix)).  For
        # Im x < 0, |exp(-ix)| < 1, so the logarithm stays on its principal branch.
        return np.exp(-0.75j * x) * (1.0 - np.exp(-1j * x)) ** -1.5

    # 2(cos tau - cos chi) = (2i sin((tau+chi)/2)) (2i sin((tau-chi)/2))
    return norm * factor(tau + chi) * factor(tau - chi)


def bulk_wightman_modes(t, chi, eps: float, lmax: int = 400) -> np.ndarray:
    """The same function as a sum over S^4 harmonics."""
    t, chi = np.broadcast_arrays(np.asarray(t, float), np.asarray(chi, float))
    x = np.cos(chi)
    previous, current = np.zeros_like(x), np.ones_like(x)       # C_l^{3/2}
    total = np.zeros(x.shape, complex)
    volume = 8.0 * math.pi ** 2 / 3.0
    for ell in range(lmax + 1):
        omega = ell + 1.5
        total += ((2 * ell + 3) / 3.0 / volume / (2.0 * omega)
                  * current * np.exp(-1j * omega * t - omega * eps))
        previous, current = current, ((2 * ell + 3) * x * current
                                      - (ell + 2) * previous) / (ell + 1)
    return total


# -- what fixes the size of the fluctuations -----------------------------------

def axial_boost(n: int, levels: int, k: int = 0) -> np.ndarray:
    """Conformal boost along the polar axis of S^n on transverse harmonic ``k``, at t = 0.

    Acts on data for degrees ``l = k, k+1, ...`` in the normalised harmonic basis.  The
    conformal Killing field ``cos(chi) cos(t) d_t - sin(chi) sin(t) d_chi`` acts as
    ``phi -> cos(chi) pi`` and ``pi -> -cos(chi) B^2 phi - sin(chi) phi' -
    ((n-1)/2) cos(chi) phi`` with ``B = l + (n-1)/2``.  It never changes k.  Writing the
    field as ``sin(chi)^k g`` turns tower k of S^n into the zonal problem of S^(n+2k).
    """
    if k < 0:
        raise ValueError("k must be nonnegative")
    m = n + 2 * k
    lam = (m - 1) / 2.0
    j = np.arange(levels)
    # cos(chi) couples j and j+1 for normalised Gegenbauer functions
    c = 0.5 * np.sqrt((j[:-1] + 1) * (j[:-1] + 2 * lam)
                      / ((j[:-1] + lam) * (j[:-1] + 1 + lam)))
    cosine = np.diag(c, 1) + np.diag(c, -1)
    # -sin(chi) d/dchi: from the commutator [Laplacian, cos] = -m cos - 2 sin d/dchi
    laplacian = -j * (j + m - 1.0)
    commutator = laplacian[:, None] * cosine - cosine * laplacian[None, :]
    minus_sin_d = (commutator + m * cosine) / 2.0
    energy = np.diag((j + lam) ** 2)
    zero = np.zeros((levels, levels))
    return np.block([[zero, cosine],
                     [-cosine @ energy + minus_sin_d - lam * cosine, zero]])


def invariant_covariances(n: int, degrees: int, *, towers: int = 1, boost: bool = True,
                          rotations: bool = False) -> np.ndarray:
    """Basis of Gaussian covariances with the requested symmetries on S^n.

    The field is expanded in degrees ``l < degrees`` and transverse harmonics
    ``k < towers``.  Unknowns are the three entries of a symmetric 2x2 block for each
    (k, l), so invariance under rotations about the axis is built in.  Time
    translation is always imposed, ``boost`` adds the boost along the axis, and
    ``rotations`` adds the full rotation group of S^n.

    The harmonics of one degree form a single real irreducible representation, so by
    Schur's lemma full rotation invariance means the same block for every k at given l.
    The boost is tridiagonal in l and the covariance block diagonal, so every
    equation kept here is exact despite the cut in degree.
    """
    if not 1 <= towers < degrees:
        raise ValueError("need 1 <= towers < degrees")
    index = {(k, ell): i for i, (k, ell) in enumerate(
        (k, ell) for k in range(towers) for ell in range(k, degrees))}
    size = 3 * len(index)
    equations = []
    for k in range(towers):
        levels = degrees - k
        omega = np.arange(levels) + k + (n - 1) / 2.0
        zero = np.zeros((levels, levels))
        generators = [np.block([[zero, np.eye(levels)], [-np.diag(omega ** 2), zero]])]
        if boost:
            generators.append(axial_boost(n, levels, k))
        block = np.zeros((len(generators) * (2 * levels) ** 2, size))
        for level in range(levels):
            for entry, (i, j) in enumerate(((0, 0), (1, 1), (0, 1))):
                cov = np.zeros((2 * levels, 2 * levels))
                cov[level + i * levels, level + j * levels] = 1.0
                cov[level + j * levels, level + i * levels] = 1.0
                block[:, 3 * index[k, level + k] + entry] = np.concatenate(
                    [(G @ cov + cov @ G.T).ravel() for G in generators])
        equations.append(block)
    if rotations:
        for (k, ell), i in index.items():
            if k:
                same = np.zeros((3, size))
                same[:, 3 * i:3 * i + 3] = np.eye(3)
                first = 3 * index[0, ell]
                same[:, first:first + 3] = -np.eye(3)
                equations.append(same)
    return null_space(np.vstack(equations), rcond=1e-11)


# -- four spacetime dimensions: the whole half-period is needed -----------------

def brane_complex_structure_phase(ell: int, nodes: int = 64) -> complex:
    """J on S^3 from the field history over one half-period.

    With ``phi(t + pi, x) = -phi(t, -x)`` the circular Hilbert transform becomes

        J phi(x) = -(1/2pi) PV int_{-pi/2}^{pi/2} [cot(t/2) phi(t, x)
                                                    + tan(t/2) phi(t, -x)] dt .

    Returns its eigenvalue on positive frequency ``ell + 1``; the answer is i.
    """
    x, w = np.polynomial.legendre.leggauss(nodes)
    t, w = (x + 1.0) * math.pi / 4.0, w * math.pi / 4.0            # 0 .. pi/2
    omega = ell + 1
    parity = -1.0 if ell % 2 else 1.0
    odd = -2j * np.sin(omega * t)                    # f(t) - f(-t), PV pairing
    return complex(-np.sum(w * (1.0 / np.tan(t / 2) + parity * np.tan(t / 2)) * odd)
                   / (2.0 * math.pi))


# -- does a closed universe live long enough? -----------------------------------

def closed_universe_conformal_lifetime(n: int, w: float) -> float:
    """Conformal time from a = 0 to a = 0 for closed FRW with p = w rho.

    In n + 1 spacetime dimensions ``a^q`` is proportional to ``sin(q eta)`` with
    ``q = (n(1 + w) - 2)/2``.  For q < 0 the same span runs from a = infinity to
    a = infinity (de Sitter for w = -1).  q = 0 has no finite span.
    """
    q = (n * (1.0 + w) - 2.0) / 2.0
    return math.inf if q == 0 else math.pi / abs(q)


def gravitational_wave_frequency_squared(ell: int, n: int, w: float) -> float | None:
    """Frequency^2 of the rescaled TT mode ``a^((n-1)/2) h`` when it is constant.

    Closed FRW with a perfect fluid.  ``h'' + (n-1)(a'/a) h' + l(l+n-1) h = 0`` for
    l >= 2 gives the potential ``-(a^m)''/a^m`` with m = (n-1)/2, which is constant only
    when a^m is a pure sine: q = m, that is w = 1/n (radiation).  None otherwise.
    """
    if ell < 2:
        raise ValueError("TT modes start at ell = 2")
    q, m = (n * (1.0 + w) - 2.0) / 2.0, (n - 1) / 2.0
    return ell * (ell + n - 1) + m * m if math.isclose(q, m) else None


# -- interaction ----------------------------------------------------------------

def homogeneous_interacting_defect(amplitude: float, coupling: float = 1.0) -> float:
    """``|A^2 u + u|/|u|`` for the l = 0 mode with the conformal self-interaction.

    In five dimensions the conformally invariant force is ``-coupling |phi|^(4/3) phi``.
    P is trivial at l = 0, so A^2 is evolution by 2 pi.
    """
    def rhs(_, y):
        return [y[1], -2.25 * y[0] - coupling * abs(y[0]) ** (4.0 / 3.0) * y[0]]
    end = solve_ivp(rhs, (0.0, 2.0 * math.pi), [amplitude, 0.0], method="DOP853",
                    rtol=1e-12, atol=1e-14 * max(amplitude, 1e-3)).y[:, -1]
    return math.hypot(end[0] + amplitude, end[1] / 1.5) / amplitude


# -- the finite BAM handle ------------------------------------------------------

def handle_geometry(a: float) -> Tuple[float, float]:
    """Neck radius ``b`` and half-length ``S`` matched to S^4 at mouth angle a."""
    if not 0.0 < a < math.pi / 2:
        raise ValueError("mouth angle must lie in (0, pi/2)")
    return math.sin(a) ** 2, math.sin(a) * math.cos(a)


def _segments(a: float, filled: bool, omega_max: float, refine: int):
    """Elements as (edges, length measure ds, areal radius r, potential).

    ``refine`` splits every element of the base mesh into that many equal parts.
    """
    if refine < 1:
        raise ValueError("refine must be a positive integer")
    b, S = handle_geometry(a)
    order_scale = max(1.0, omega_max / 12.0)
    pieces = []
    if filled:
        cells = max(2, math.ceil(a * order_scale * 1.2))
        pieces.append((np.linspace(0.0, a, cells + 1),
                       lambda x: np.ones_like(x), np.sin, 2.25))
    else:
        top = math.asinh(S / b)
        cells = max(4, math.ceil(top * 1.5), math.ceil(S * order_scale * 3))
        pieces.append((np.linspace(0.0, top, cells + 1),
                       lambda x: b * np.cosh(x), lambda x: b * np.cosh(x), 0.0))
    # Exterior elements grow away from the mouth.
    edges = [a]
    while edges[-1] < math.pi / 2:
        edges.append(min(math.pi / 2, edges[-1]
                         + min(0.5 * edges[-1], 1.2 / order_scale)))
    pieces.append((np.array(edges), lambda x: np.ones_like(x), np.sin, 2.25))

    def split(edges):
        steps = np.arange(refine) / refine
        inner = (edges[:-1, None] + np.diff(edges)[:, None] * steps).ravel()
        return np.append(inner, edges[-1])
    return [(split(edges), *rest) for edges, *rest in pieces]


def _assemble_handle(a, k, omega_max, filled, refine, order, profile=None, region=1):
    """``(K, M, near, far, K_first, M_first)`` on the half circle, node 0 at the neck centre.

    The profile is a function of chi on the exterior (``region=1``) or of the proper
    distance s from the neck centre (``region=0``).  ``near`` and ``far`` are its loads on
    this half and the mirrored one; the last two matrices hold the neck (or cap) alone.
    """
    if region == 0 and filled:
        raise ValueError("the filled cap has no neck")
    x, w = np.polynomial.legendre.leggauss(order + 4)
    nodes = np.cos(math.pi * np.arange(order, -1, -1) / order)
    vander = np.polynomial.legendre.legvander(nodes, order)
    inverse = np.linalg.inv(vander)
    shape = np.polynomial.legendre.legvander(x, order) @ inverse
    slope = np.polynomial.legendre.legval(
        x, np.polynomial.legendre.legder(np.eye(order + 1), axis=0)).T @ inverse
    pieces = _segments(a, filled, omega_max, refine)
    count = sum(len(p[0]) - 1 for p in pieces)
    size = count * order + 1
    K, M = np.zeros((size, size)), np.zeros((size, size))
    near, far = np.zeros(size), np.zeros(size)      # profile on this side, and mirrored
    start = 0
    for index, (edges, measure, radius, potential) in enumerate(pieces):
        for left, right in zip(edges[:-1], edges[1:]):
            half = (right - left) / 2.0
            y = left + half * (x + 1.0)
            ds, r = measure(y), radius(y)
            mass = w * half * ds * r ** 3
            stiff = w / half / ds * r ** 3
            block = slice(start, start + order + 1)
            K[block, block] += (slope.T * stiff) @ slope
            K[block, block] += (shape.T * (mass * (potential + k * (k + 2) / r ** 2))) @ shape
            M[block, block] += (shape.T * mass) @ shape
            if profile is not None and index == region:
                here = y if region else handle_geometry(a)[0] * np.sinh(y)
                mirror = math.pi - y if region else -here
                near[block] += shape.T @ (mass * profile(here))
                far[block] += shape.T @ (mass * profile(mirror))
            start += order
        if index == 0:
            K_first, M_first = K.copy(), M.copy()
    return K, M, near, far, K_first, M_first


def _solve_handle(a, k, omega_max, filled, refine, order, profile=None, region=1):
    """Modes as ``(omega, P-parity, overlap)``; overlap is None without a profile."""
    K, M, near, far, _, _ = _assemble_handle(a, k, omega_max, filled, refine, order,
                                             profile, region)
    size = len(K)
    modes = []
    for reflection in (1, -1):
        first = 0 if filled and k == 0 or not filled and reflection == 1 else 1
        last = size if reflection == 1 else size - 1
        keep = slice(first, last)
        parity = reflection * (-1) ** k
        # Solve for 1/omega^2.  K is positive definite, and the low modes keep their
        # relative accuracy although the weights span b^3 to 1.
        window = dict(subset_by_value=(omega_max ** -2, np.inf))
        if profile is None:
            values = eigh(M[keep, keep], K[keep, keep], eigvals_only=True, **window)
            modes += [(1.0 / math.sqrt(v), parity, None) for v in values]
            continue
        values, vectors = eigh(M[keep, keep], K[keep, keep], **window)
        # vectors have u K u = 1, so u M u = value; the full circle doubles it.
        overlap = (near + reflection * far)[keep] @ vectors / np.sqrt(2.0 * values)
        modes += [(1.0 / math.sqrt(v), parity, h) for v, h in zip(values, overlap)]
    return sorted(modes, key=lambda mode: mode[0])


def handle_spectrum(a: float, k: int, *, omega_max: float = 12.0, filled: bool = False,
                    refine: int = 1, order: int = 12) -> List[Tuple[float, int]]:
    """``[(omega, P-parity), ...]`` up to omega_max for S^3 harmonic ``k``.

    High-order Galerkin elements on the half circle from the neck centre to the
    equator.  The join carries no shell, so continuity of u is imposed and the flux
    condition is natural.  ``filled`` replaces the neck by the missing cap of S^4.
    """
    return [(omega, parity) for omega, parity, _ in
            _solve_handle(a, k, omega_max, filled, refine, order)]


def handle_couplings(a: float, profile, *, omega_max: float = 40.0, filled: bool = False,
                     refine: int = 1, order: int = 12
                     ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(omega, parity, h)`` for k = 0, with ``h_j`` the integral of ``profile * u_j``.

    ``profile(chi)`` lives on the exterior a <= chi <= pi - a and is zero in the neck.
    Modes are normalised over the whole circle.
    """
    modes = _solve_handle(a, 0, omega_max, filled, refine, order, profile)
    omega, parity, overlap = (np.array(column, float) for column in zip(*modes))
    return omega, parity, overlap


def handle_spectrum_by_shooting(a: float, k: int, brackets: Sequence[Tuple[float, int]],
                                width: float = 1e-3) -> List[float]:
    """Independent check: integrate from the neck centre and match at the equator."""
    b, S = handle_geometry(a)

    def mismatch(omega: float, reflection: int) -> float:
        def neck(s, y):
            r2 = s * s + b * b
            return [y[1] / r2 ** 1.5, (k * (k + 2) / r2 - omega ** 2) * r2 ** 1.5 * y[0]]

        def outside(c, y):
            r = math.sin(c)
            return [y[1] / r ** 3, (k * (k + 2) / r ** 2 + 2.25 - omega ** 2) * r ** 3 * y[0]]
        y0 = [1.0, 0.0] if reflection == 1 else [0.0, b ** 3]
        opts = dict(method="DOP853", rtol=1e-12, atol=1e-16)
        mid = solve_ivp(neck, (0.0, S), y0, **opts).y[:, -1]
        end = solve_ivp(outside, (a, math.pi / 2), mid, **opts).y[:, -1]
        return end[1] if reflection == 1 else end[0]

    out = []
    for omega, parity in brackets:
        reflection = parity * (-1) ** k
        out.append(brentq(mismatch, omega - width, omega + width,
                          args=(reflection,), xtol=1e-12))
    return out


def transport_eigenvalue(omega: float, parity: int) -> complex:
    """Eigenvalue of A = P U(pi) on a positive-frequency mode."""
    return parity * complex(math.cos(math.pi * omega), -math.sin(math.pi * omega))


def summarise_modes(modes: Sequence[Tuple[float, int]]) -> List[Dict[str, float]]:
    """Defect from J = i and sign of the symplectic norm for each mode."""
    rows = []
    for omega, parity in modes:
        z = transport_eigenvalue(omega, parity)
        rows.append({"omega": omega, "parity": parity, "defect": abs(z - 1j),
                     "norm": z.imag})
    return rows


def first_norm_failure(modes: Sequence[Tuple[float, int]]) -> float | None:
    """Lowest frequency at which ``Omega(f, A f)`` is not positive.

    This is where the quadratic form becomes indefinite.  It is not an accuracy limit
    for ``A = J``: the defect is already of order one below it, and single modes above it
    can be close to i again.  Use :func:`accuracy_band` for accuracy.
    """
    for row in summarise_modes(modes):
        if row["norm"] <= 0.0:
            return row["omega"]
    return None


def accuracy_band(modes: Sequence[Tuple[float, int]], tolerance: float) -> float | None:
    """Frequency of the first mode with ``|z - i| > tolerance``.

    Every mode below it is within the tolerance, so this is the band where A can be used
    as J to that accuracy.  None if every supplied mode is.
    """
    for row in summarise_modes(modes):
        if row["defect"] > tolerance:
            return row["omega"]
    return None
