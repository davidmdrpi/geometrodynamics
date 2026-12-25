"""Does the smooth neck keep its shape? All small changes of its metric and of its flux, at once.

Protocol: docs/smooth_neck_prereg.md. Results: docs/smooth_neck.md.

The empty neck stands in flat space, with b = 1 (see smooth_neck.py):

    ds^2 = -N^2 dt^2 + W^2 dtheta^2 + dl^2 + R^2 dOmega_3^2,   N^2 = 1 - Q / R^2,   W^2 = (1 - 1 / R^2) / (1 - Q).

Its three-form is H = p vol(S^3) with p^2 = 8 Q. The unknowns are the 21 components of the change h_ab of the metric and
the 15 components of the two-form B_ab, with dB the change of H. In the gauge
``nabla^a (h_ab - g_ab h / 2) = 0 = nabla^a B_ab`` the linear equations are

    -1/2 nabla^2 h_ab - R_acbd h^cd + (R_ac h^c_b + R_bc h^c_a) / 2 = change of (H_acd H_b^cd - g_ab H^2 / 6) / 4,
    nabla^c (dB_cab - h_c^d H_dab - h_a^d H_cdb - h_b^d H_cad + h H_cab / 2) = 0.

Modes go as ``exp(q t + i m theta)``, and lambda = q^2 is the eigenvalue. A real lambda > 0 grows. A complex one comes
with its conjugate, and one of the four roots +-q grows.

Sphere. In the left-invariant frame the functions of degree k are a spin k/2. Together with the spin 0, 1 or 2 of the
components it adds up to a spin J, which is conserved. J = k/2 are the shapes made from scalar harmonics of degree k,
J = k/2 - 1 those from vector harmonics of degree k - 1, and J = k/2 - 2 those from tensor harmonics of degree k - 2.
J > k/2 gives their mirror images. Under Omega -> -Omega every one of them gets the factor (-1)^k.

BAM's antipodal neck identifies (theta, Omega) with (theta + pi, -Omega). It allows the modes with even k + m only.

Coordinates. The gauge still allows changes xi^a of the coordinates with ``nabla^2 xi_a + R_ab xi^b = 0``. They move
nothing, but some of them grow. Each such solution appears twice among the modes: as itself, and as a violation of the
gauge condition. ``growing`` takes both out.

Continuum. The distance is turned into the complex plane, x = |x| e^(i turn) with x^2 = R^2 - 1. This leaves modes that
belong to the neck where they are, and moves all others to Im lambda > 0, except for the edge -m^2 / L^2 itself.
"""

from __future__ import annotations

import functools
import math
from typing import Dict, List

import numpy as np
from numpy.polynomial import chebyshev
from scipy.linalg import null_space

TIME, CIRCLE, OUT, SPHERE = 0, 1, 2, (3, 4, 5)       # the frame. ``TIME`` is the direction z = i t
EPSILON = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPSILON[_i, _j, _k], EPSILON[_i, _k, _j] = 1, -1
FLUX = np.zeros((6, 6, 6))
FLUX[3:, 3:, 3:] = EPSILON

PLANES = dict(zl=[(0, 2)], cl=[(1, 2)], zc=[(0, 1)], zS=[(0, i) for i in SPHERE], cS=[(1, i) for i in SPHERE],
              lS=[(2, i) for i in SPHERE], SS=[(3, 4), (3, 5), (4, 5)])       # planes with the same curvature


def _basis() -> np.ndarray:
    """21 symmetric and then 15 antisymmetric tensors, orthonormal"""
    out = []
    for a in range(6):
        for b in range(a, 6):
            t = np.zeros((6, 6))
            t[a, b] = t[b, a] = 1 if a == b else math.sqrt(0.5)
            out.append(t)
    for a in range(6):
        for b in range(a + 1, 6):
            t = np.zeros((6, 6))
            t[a, b], t[b, a] = math.sqrt(0.5), -math.sqrt(0.5)
            out.append(t)
    return np.array(out)


TENSORS = _basis()
METRIC, FORM = TENSORS.copy(), TENSORS.copy()            # the part of every basis tensor that is h, and that is B
METRIC[21:], FORM[:21] = 0, 0


def _read(t: np.ndarray) -> np.ndarray:
    """Matrix of a linear map from its values (field, a, b) on the basis"""
    return np.einsum("pab,qab->pq", TENSORS, t)


def _rotate(m: np.ndarray, rank: int) -> np.ndarray:
    """Matrix of a small rotation of the frame, for vectors or for tensors"""
    if rank == 1:
        return m
    return _read(np.einsum("ac,qcb->qab", m, TENSORS) + np.einsum("bc,qac->qab", m, TENSORS))


def _plane(a: int, b: int) -> np.ndarray:
    out = np.zeros((6, 6))
    out[a, b], out[b, a] = 1, -1
    return out


def _lowered(h: np.ndarray, H: np.ndarray) -> np.ndarray:
    """h_a^d H_dbc + h_b^d H_adc + h_c^d H_abd - h H_abc / 2"""
    return (np.einsum("pad,dbc->pabc", h, H) + np.einsum("pbd,adc->pabc", h, H) + np.einsum("pcd,abd->pabc", h, H)
            - 0.5 * np.einsum("paa,bcd->pbcd", h, H))


def _curvature(rank: int) -> Dict[str, np.ndarray]:
    """What the curvature of each kind of plane adds to the equations"""
    out = {}
    for name, planes in PLANES.items():
        if rank == 1:                                    # - R_ab xi^b / 2
            out[name] = -0.5 * sum(np.diag(np.eye(6)[a] + np.eye(6)[b]) for a, b in planes)
            continue
        t = np.zeros_like(TENSORS)
        for a, b in planes:
            t[:, a, b] += METRIC[:, b, a] - FORM[:, a, b]
            t[:, b, a] += METRIC[:, a, b] - FORM[:, b, a]
            t[:, a, a] -= METRIC[:, b, b]
            t[:, b, b] -= METRIC[:, a, a]
            for c in (a, b):
                t[:, c, :] += TENSORS[:, c, :] / 2
                t[:, :, c] += TENSORS[:, :, c] / 2
        out[name] = _read(t)
    return out


def _flux_terms():
    """Terms with one derivative along each direction, with the derivative of H, and with H twice"""
    def stress(d_form):                                  # change of -(H_acd H_b^cd - g_ab H^2 / 6) / 4 through dB
        s = np.einsum("pacd,bcd->pab", d_form, FLUX)
        s = s + np.swapaxes(s, 1, 2)
        return -(s - np.einsum("pacd,acd->p", d_form, FLUX)[:, None, None] * np.eye(6) / 3) / 4

    along = []
    lowered = _lowered(METRIC, FLUX)
    for a in range(6):
        d_form = np.zeros((36, 6, 6, 6))
        d_form[:, a] += FORM
        d_form[:, :, :, a] += FORM
        d_form[:, :, a, :] += np.swapaxes(FORM, 1, 2)
        along.append(_read(stress(d_form)) + 0.5 * _read(lowered[:, a]))
    slope = 0.5 * _read(_lowered(METRIC, -3 * FLUX)[:, OUT])
    for i in SPHERE:                                     # H changes along the sphere, because the frame turns outwards
        m = _plane(i, OUT)
        turned = (np.einsum("ae,ebd->abd", m, FLUX) + np.einsum("be,aed->abd", m, FLUX)
                  + np.einsum("de,abe->abd", m, FLUX))
        slope = slope + 0.5 * _read(_lowered(METRIC, turned)[:, i])
    square = -2 * np.einsum("acd,bed,pce->pab", FLUX, FLUX, METRIC)
    square = square - (6 * METRIC - 3 * np.einsum("acd,bcd,pab->p", FLUX, FLUX, METRIC)[:, None, None] * np.eye(6)) / 6
    return along, slope, -_read(square) / 4


def _spin(j: float) -> np.ndarray:
    m = j - np.arange(int(round(2 * j)) + 1)
    up = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1)
    return np.array([(up + up.T) / 2, (up - up.T) / 2j, np.diag(m)], complex)


@functools.lru_cache(None)
def sector(k: int, two_J: int, rank: int = 2) -> List[Dict]:
    """The equations for one k and J, as small matrices. For J = k/2 they fall into two independent parts."""
    functions, size = _spin(k / 2), 36 if rank == 2 else 6
    one, J = np.eye(k + 1), two_J / 2
    turn = [_rotate(np.block([[np.zeros((3, 6))], [np.zeros((3, 3)), EPSILON[i].T]]), rank) for i in range(3)]
    tilt = [_rotate(_plane(i, OUT), rank) for i in SPHERE]
    total = [np.kron(1j * turn[i], one) + np.kron(np.eye(size), functions[i]) for i in range(3)]
    along = [np.kron(np.eye(size), -2j * functions[i]) + np.kron(turn[i], one) for i in range(3)]
    tilts = [np.kron(t, one) for t in tilt]
    whole = np.eye(size * (k + 1))
    condition = [sum(t @ t for t in total) - J * (J + 1) * whole, total[2] - J * whole]
    if rank == 2:
        on_sphere = sum(np.einsum("pab,qab->pq", TENSORS[:, [i]], TENSORS[:, [i]]) for i in SPHERE)
        loose = np.kron(np.diag([0.0] * 21 + [float(x < 0.9) for x in np.diag(on_sphere)[21:]]), one)
        flux_along, flux_slope, flux_square = _flux_terms()
    keep = [np.zeros_like(condition[1])] if rank == 1 or two_J != k else [loose, np.eye(len(loose)) - loose]
    parts = []
    for other in keep:
        U = null_space(np.vstack(condition + [other]), rcond=1e-10)
        if not U.shape[1]:
            continue

        def cut(matrix):
            return U.conj().T @ matrix @ U

        def small(matrix):
            return cut(np.kron(matrix, one))

        in_time = (np.arange(6) == TIME).astype(float)
        time_like = np.diag(in_time) if rank == 1 else _read(TENSORS * np.abs(in_time[:, None] - in_time))
        weight, V = np.linalg.eigh(-1j * small(_rotate(_plane(CIRCLE, OUT), rank)) + 0.01 * small(time_like))
        U = U @ V
        n = U.shape[1]
        part = dict(size=n, basis=U, weight=np.round(weight).astype(int),
                    odd=np.round(np.diag(small(time_like)).real).astype(int),
                    time=small(_rotate(_plane(TIME, OUT), rank)), circle=small(_rotate(_plane(CIRCLE, OUT), rank)),
                    sphere=[cut(sum(a @ a for a in along)), cut(sum(a @ t + t @ a for a, t in zip(along, tilts))),
                            cut(sum(t @ t for t in tilts))],
                    curvature={name: small(m) for name, m in _curvature(rank).items()},
                    flux=[np.zeros((n, n))] * 7)
        if rank == 2:
            part["flux"] = [small(flux_along[a]) for a in (TIME, CIRCLE, OUT)] + [
                cut(sum(np.kron(flux_along[i], one) @ a for i, a in zip(SPHERE, along))),
                cut(sum(np.kron(flux_along[i], one) @ t for i, t in zip(SPHERE, tilts))),
                small(flux_slope), small(flux_square)]
        parts.append(part)
    return parts


def background(x: np.ndarray, flux: float) -> Dict[str, np.ndarray]:
    """The neck and its first two derivatives with respect to l, as functions of x = sqrt(R^2 - 1)"""
    R = np.sqrt(x * x + 1)
    N, long = np.sqrt(R * R - flux) / R, 1 / math.sqrt(1 - flux)
    dN = x * flux / R ** 4
    out = dict(N=N, dN=dN, ddN=N * flux * (1 / R ** 4 - 4 * x * x / R ** 6), W=long * x / R, dW=N * long / R ** 3,
               ddW=dN * long / R ** 3 - 3 * N * N * long * x / R ** 5, R=R, dR=N * x / R)
    out["ddR"] = dN * x / R + N * N / R ** 3
    return out


def _equations(part: Dict, g: Dict, flux: float, m: int, q: float):
    """Coefficients of f, f' and f'' at every point. Components with one index in time are divided by i q."""
    def field(matrix, by):
        return np.asarray(by)[:, None, None] * matrix

    N, W, R = g["N"], g["W"], g["R"]
    one, H = np.eye(part["size"]), math.sqrt(8 * flux) / R ** 3
    time = field(one, 1j * q / N) + field(part["time"], g["dN"] / N)
    circle = field(one, 1j * m / W) + field(part["circle"], g["dW"] / W)
    aa, at, tt = part["sphere"]
    zero = -0.5 * (time @ time + circle @ circle + field(aa, 1 / R ** 2) + field(at, g["dR"] / R ** 2)
                   + field(tt, (g["dR"] / R) ** 2))
    curved = dict(zl=-g["ddN"] / N, cl=-g["ddW"] / W, zc=-g["dN"] * g["dW"] / (N * W), zS=-g["dN"] * g["dR"] / (N * R),
                  cS=-g["dW"] * g["dR"] / (W * R), lS=-g["ddR"] / R, SS=(1 - g["dR"] ** 2) / R ** 2)
    zero = zero + sum(field(part["curvature"][name], value) for name, value in curved.items())
    by_time, by_circle, by_out, by_sphere, by_tilt, slope, square = part["flux"]
    zero = zero + field(one, H) @ (by_time @ time + by_circle @ circle + field(by_sphere, 1 / R)
                                   + field(by_tilt + slope, g["dR"] / R)) + field(square, H ** 2)
    first = field(one, -0.5 * (g["dN"] / N + g["dW"] / W + 3 * g["dR"] / R)) + field(by_out, H)
    scale = (1j * q) ** (part["odd"][None, :] - part["odd"][:, None])
    return zero * scale, first * scale, np.broadcast_to(-0.5 * one, zero.shape)


def _functions(y: np.ndarray, t: np.ndarray, power: int, scale: float, phase: complex, g: Dict):
    """Rational functions that behave as x^power at the neck and as x^-2 far away, with two derivatives along l"""
    one, r2 = np.eye(len(t)), y * y + scale ** 2
    w = (y / np.sqrt(r2)) ** power / r2
    dlog = power / y - (power + 2) * y / r2
    ddlog = -power / y ** 2 - (power + 2) / r2 + 2 * (power + 2) * (y / r2) ** 2
    dt, ddt = 4 * scale ** 2 * y / r2 ** 2, 4 * scale ** 2 / r2 ** 2 - 16 * (scale * y) ** 2 / r2 ** 3
    T, dT, ddT = (chebyshev.chebval(t, chebyshev.chebder(one, n, axis=0)).T for n in range(3))
    f = w[:, None] * T
    df = ((w * dlog)[:, None] * T + (w * dt)[:, None] * dT) / phase
    ddf = ((w * (dlog ** 2 + ddlog))[:, None] * T + (w * (2 * dlog * dt + ddt))[:, None] * dT
           + (w * dt ** 2)[:, None] * ddT) / phase ** 2
    N = g["N"]
    return f, N[:, None] * df, (N * N)[:, None] * ddf + g["dN"][:, None] * df


def eigenvalues(part: Dict, flux: float, m: int, points: int = 44, scale: float = 1.0,
                turn: float = 0.35) -> np.ndarray:
    """All lambda = q^2 b^2 of one part, from collocation at ``points`` values of x between 0 and infinity"""
    t = np.cos(np.pi * (np.arange(points) + 0.5) / points)
    y, phase = scale * np.sqrt((1 + t) / (1 - t)), np.exp(1j * turn)
    g = background(y * phase, flux)
    f = {p: _functions(y, t, p, scale, phase, g) for p in set(abs(m + part["weight"]))}
    f = [np.array([f[abs(m + w)][n] for w in part["weight"]]) for n in range(3)]             # (component, point, basis)
    one, two = (sum(np.einsum("prc,cpj->rpcj", c, d) for c, d in zip(_equations(part, g, flux, m, q), f))
                for q in (1, 2))
    size = part["size"] * points                       # the equations are linear in q^2, so two values of q are enough
    by_q2 = ((two - one) / 3).reshape(size, size)
    rest = one.reshape(size, size) - by_q2
    row = np.abs(rest).max(1) + np.abs(by_q2).max(1)
    return np.linalg.eigvals(np.linalg.solve(-by_q2 / row[:, None], rest / row[:, None]))


def _that_grow(parts: List[Dict], flux: float, m: int, least: float, fastest: float, grid: Dict) -> List[complex]:
    """Growth rates q of all modes that belong to the neck. Errors of the grid may lift a real lambda > 0 a little."""
    out = []
    for part in parts:
        for value in eigenvalues(part, flux, m, **grid):
            q = np.sqrt(complex(value))
            if value.imag <= 0.1 * max(value.real, 0) and q.real > least and abs(q.imag) < fastest:
                out.append(q)
    return out


def growing(flux: float, k: int, m: int, *, least: float = 0.005, fastest: float = None, **grid) -> Dict:
    """Growth rates (times b) of the shapes of degree k with the momentum m around the circle.

    ``shapes`` are those that are left when every solution for the coordinates has been taken out twice. Oscillations
    faster than ``fastest`` are not looked at. ``unmatched`` counts solutions for the coordinates that were not found
    twice among the modes, and must be zero. The two are a double root, so a grid finds them only to about 1e-3.
    Above Q = 0.8 the default grid is too coarse, and shows modes that are not there.
    """
    fastest = 1.2 * (k + m + 2) if fastest is None else fastest
    shapes, coordinates, unmatched = [], [], 0
    for two_J in range(k, max(k - 5, -1), -2):
        left = _that_grow(sector(k, two_J), flux, m, least, fastest, grid)
        for q in _that_grow(sector(k, two_J, rank=1), flux, m, least, fastest, grid):
            coordinates.append(q)
            for _ in range(2):
                near = min(range(len(left)), key=lambda i: abs(left[i] - q), default=None)
                if near is not None and abs(left[near] - q) < 0.01 * (1 + abs(q)):
                    left.pop(near)
                else:
                    unmatched += 1
        shapes += left
    return dict(shapes=shapes, coordinates=coordinates, unmatched=unmatched)
