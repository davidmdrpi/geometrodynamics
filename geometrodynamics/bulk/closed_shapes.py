"""Which small changes of the closed space with two fluxes grow? All of its metric, fluxes and wound field at once.

Protocols: docs/second_flux_prereg.md and docs/vortex_shapes_prereg.md. Results: docs/second_flux.md and
docs/vortex_shapes.md.

The space at rest is that of two_flux_space.py. ``neck_shapes`` treats one neck with one flux in flat space, and this
module extends it by the second flux, the field n, the cosmological constant and the other half of the space. There are
46 unknowns: the changes h_ab of the metric (21), B_ab of the two-form behind the first flux (15), a_a of the Maxwell
field (6), and x of the field n (4: along chi, and three along the sphere), times sqrt(F). The linear equations are

    -1/2 nabla^2 h_ab - R_acbd h^cd + (R_ac h^c_b + R_bc h^c_a) / 2 = change of
        Lambda g_ab / 2 + (H_acd H_b^cd - g_ab H^2 / 6) / 4 + F_ac F_b^c - g_ab F^2 / 8 + d_a n . d_b n - nabla_(a w_b),
    nabla^c (dB_cab - h_c^d H_dab - h_a^d H_cdb - h_b^d H_cad + h H_cab / 2) = 0,
    nabla^c (da_ca - h_c^d F_da - h_a^d F_cd + h F_ca / 2) = 0,
    D^2 x + |dn|^2 x - (x . d_a n) d^a n - h^ab (nabla_a d_b n) - w^a d_a n = 0,      w_a = c x . d_a n,

in the gauge ``nabla^b (h_ab - g_ab h / 2) = w_a``, ``nabla^a B_ab = 0``, ``nabla^a a_a = 0``. Modes go as
``exp(q t + i m theta)``, and lambda = q^2 is the eigenvalue. A real lambda > 0 grows, and so does every complex one.

Vortex field. If ``space["vortex"]`` is true there is one more field, a complex scalar phi = g(l) exp(i theta) with the
potential U(|phi|), both without their factors of kappa. It vanishes on both necks. d_a phi . d_b phi + g_ab U / 2 is
added on the right of the first equation, and c y . d_a phi to w_a. The change y of the field has two components, along
phi and along its phase. They turn with the phase, once around the circle:

    nabla^2 y - (U'' y_1, U' y_2 / g) - h^ab (nabla_a d_b phi) - w^a d_a phi = 0.

``fields`` then has g, dg, ddg, U, dU and ddU = (U'', U' / g) as well. Changes of the coordinates and violations of the
gauge condition obey the equation below with d_a phi . d_b phi added to d_a n . d_b n.

False modes. The number c may be chosen freely, and nothing real depends on it. Changes xi^a of the coordinates alone
solve ``nabla^2 xi_a + R_ab xi^b = c (d_a n . d_b n) xi^b``. By Bianchi's identity a violation of the gauge condition
solves the same equation with c = 2, whatever c is. So both kinds are known beforehand. ``growing`` takes them out.

Sphere. As in ``neck_shapes``, k is the degree of the functions on S^3, and J = k/2, k/2 - 1, k/2 - 2 are the shapes
from scalar, vector and tensor harmonics. Under Omega -> -Omega all of them get the factor (-1)^k.

Two halves. ``mirror`` = +1 or -1 says how a mode changes when the two halves of the space are exchanged, together with
a -> -a and chi -> pi - chi. The space at rest does not change then. BAM's antipodal map (l, Omega) -> (2 l_eq - l,
-Omega) with a -> -a and n -> -n allows only modes with ``mirror = (-1)^k``. If the map also contains half a turn of the
circle, it is ``(-1)^(k + m)``.
"""

from __future__ import annotations

import functools
import math
from typing import Dict, List

import numpy as np
from numpy.polynomial import chebyshev
from scipy.linalg import block_diag, null_space

from geometrodynamics.bulk import neck_shapes as one_neck
from geometrodynamics.bulk.neck_shapes import CIRCLE, EPSILON, METRIC, OUT, PLANES, SPHERE, TENSORS, TIME
from geometrodynamics.bulk.two_flux_space import fields

FORM, FIELD = slice(36, 42), slice(42, 46)                   # where a_a and x stand among the 46 components
VORTEX = slice(46, 48)                                       # and y, if there is a vortex on each neck
ONE = np.eye(6)
SECOND = np.zeros((6, 6))                                    # the direction of the second flux
SECOND[OUT, CIRCLE], SECOND[CIRCLE, OUT] = 1, -1
IN_TIME = (np.arange(6) == TIME).astype(float)
FLIP = np.where(np.arange(6) == OUT, -1.0, 1.0)              # l -> -l for a vector
MIRROR = np.concatenate([np.einsum("pab,a,b,pab->p", TENSORS, FLIP, FLIP, TENSORS), -FLIP, [-1, 1, 1, 1, 1, 1]])
ODD_IN_TIME = np.concatenate([np.einsum("pab,ab->p", TENSORS ** 2, np.abs(IN_TIME[:, None] - IN_TIME)), IN_TIME,
                              np.zeros(6)])


def _whole(tensors=None, form=None, field=None) -> np.ndarray:
    """A matrix for all 46 components from its three blocks"""
    return block_diag(np.zeros((36, 36)) if tensors is None else tensors, np.zeros((6, 6)) if form is None else form,
                      np.zeros((4, 4)) if field is None else field)


def _turned(m: np.ndarray) -> np.ndarray:
    """A small rotation of the frame, for h, B and a"""
    return _whole(one_neck._rotate(m, 2), m)


def _lowered(F: np.ndarray) -> np.ndarray:
    """h_c^d F_da + h_a^d F_cd - h F_ca / 2 for every basis tensor h, with the indices (h, c, a)"""
    return (np.einsum("pcd,da->pca", METRIC, F) + np.einsum("pad,cd->pca", METRIC, F)
            - 0.5 * np.einsum("pdd,ca->pca", METRIC, F))


def _second_flux():
    """Terms with one derivative along each direction, with N'/N and with R'/R, and with the second flux twice"""
    along = []
    for a in range(6):
        change = np.einsum("a,qc->qac", ONE[a], ONE) - np.einsum("c,qa->qac", ONE[a], ONE)
        stress = np.einsum("qac,bc->qab", change, SECOND)
        stress = stress + stress.swapaxes(1, 2) - 0.25 * np.einsum("qcd,cd->q", change, SECOND)[:, None, None] * ONE
        m = np.zeros((46, 46))
        m[:36, FORM] = -np.einsum("pab,qab->pq", TENSORS, stress)
        m[FORM, :36] = 0.5 * _lowered(SECOND)[:, a].T
        along.append(m)

    def tilted(a):                                         # the flux changes, because the frame turns outwards
        m = one_neck._plane(a, OUT)
        return _lowered(m @ SECOND + SECOND @ m.T)[:, a]

    by_lapse, by_radius, square = (np.zeros((46, 46)) for _ in range(3))
    by_lapse[FORM, :36] = 0.5 * (tilted(TIME) - _lowered(SECOND)[:, OUT]).T
    by_radius[FORM, :36] = 0.5 * (sum(tilted(i) for i in SPHERE) - 3 * _lowered(SECOND)[:, OUT]).T
    twice = np.einsum("pcd,ac,bd->pab", METRIC, SECOND, SECOND)
    twice = twice + METRIC / 4 - np.einsum("paa->p", twice)[:, None, None] * ONE / 4
    square[:36, :36] = np.einsum("pab,qab->pq", TENSORS, twice)
    return along, by_lapse, by_radius, square


def _by_slopes(legs: np.ndarray, block: slice) -> np.ndarray:
    """Terms with one derivative, for a field. ``legs`` are the directions of its slopes in space and in the target."""
    along = np.zeros((6, len(legs), block.stop, block.stop))
    for a in range(6):
        for n, leg in enumerate(legs):
            stress = np.einsum("aq,b->qab", leg, ONE[a])
            along[a, n][:36, block] = -np.einsum("pab,qab->pq", TENSORS, stress + stress.swapaxes(1, 2))
    return along


def _bend(pairs, block: slice) -> np.ndarray:
    """h^ab times the second derivatives of a field, from pairs of directions in space and one in the target"""
    m = np.zeros((block.stop, block.stop))
    for a, b, target in pairs:
        m[block.start + target, :36] += METRIC[:, a, b]
    return m


def _wound_field():
    """Terms with one derivative, for the parts of dn along l and along the sphere, and the second derivatives of n"""
    legs = np.zeros((2, 6, 4))                               # directions of space and of the target
    legs[0, OUT, 0] = 1
    for n, i in enumerate(SPHERE):
        legs[1, i, 1 + n] = 1
    bends = dict(l=[(OUT, OUT, 0)], z=[(TIME, TIME, 0)], c=[(CIRCLE, CIRCLE, 0)], S=[(i, i, 0) for i in SPHERE],
                 lS=2 * [(OUT, i, 1 + n) for n, i in enumerate(SPHERE)])
    return _by_slopes(legs, FIELD), {name: _bend(pairs, FIELD) for name, pairs in bends.items()}


def _vortex_field():
    """The same for the field around the circle, with its parts along l and along the circle. Its two directions in the
    target are that of the field itself and that of its phase."""
    legs = np.zeros((2, 6, 2))
    legs[0, OUT, 0] = legs[1, CIRCLE, 1] = 1
    bends = dict(l=[(OUT, OUT, 0)], z=[(TIME, TIME, 0)], c=[(CIRCLE, CIRCLE, 0)], S=[(i, i, 0) for i in SPHERE],
                 lc=2 * [(OUT, CIRCLE, 1)])
    return _by_slopes(legs, VORTEX), {name: _bend(pairs, VORTEX) for name, pairs in bends.items()}


@functools.lru_cache(None)
def sector(k: int, two_J: int, rank: int = 2, vortex: bool = False) -> List[Dict]:
    """The equations for one k and J, as small matrices. ``rank`` 1 is for changes of the coordinates."""
    functions, one, J = one_neck._spin(k / 2), np.eye(k + 1), two_J / 2
    size = 6 if rank == 1 else 48 if vortex else 46

    def wide(m):                                             # leaves room for y
        return np.pad(m, (0, size - len(m)))

    turns = [np.block([[np.zeros((3, 6))], [np.zeros((3, 3)), EPSILON[i].T]]) for i in range(3)]
    tilts = [[one_neck._plane(i, OUT) for i in SPHERE]]
    time, circle = one_neck._plane(TIME, OUT), one_neck._plane(CIRCLE, OUT)
    odd, mirror = IN_TIME, FLIP
    if rank == 2:
        turns = [_whole(one_neck._rotate(t, 2), t, block_diag([[0.0]], EPSILON[i].T)) for i, t in enumerate(turns)]
        on_target = []
        for n in range(3):                                   # the frame of the target turns as well
            m = np.zeros((4, 4))
            m[1 + n, 0], m[0, 1 + n] = 1, -1
            on_target.append(_whole(field=m))
        turns, tilts = [wide(t) for t in turns], [[wide(_turned(t)) for t in tilts[0]], [wide(t) for t in on_target]]
        time, circle, odd, mirror = wide(_turned(time)), wide(_turned(circle)), ODD_IN_TIME[:size], MIRROR[:size]
    phase = np.zeros((size, size))                           # the direction of the phase turns along the circle
    if rank == 2 and vortex:
        phase[47, 46], phase[46, 47] = 1, -1
    total = [np.kron(1j * turns[i], one) + np.kron(np.eye(size), functions[i]) for i in range(3)]
    along = [np.kron(np.eye(size), -2j * functions[i]) + np.kron(turns[i], one) for i in range(3)]
    whole = np.eye(size * (k + 1))
    condition = [sum(t @ t for t in total) - J * (J + 1) * whole, total[2] - J * whole]
    keep = [np.zeros((1, len(whole)))]
    if rank == 2 and two_J == k:                             # B with at most one index on the sphere is independent
        loose = np.zeros(size)
        loose[21:36] = np.abs(TENSORS[21:, 3:, 3:]).sum((1, 2)) < 0.1
        keep = [np.kron(np.diag(loose), one), np.kron(np.diag(1 - loose), one)]
    parts = []
    for other in keep:
        U = null_space(np.vstack(condition + [other]), rcond=1e-10)
        if not U.shape[1]:
            continue

        def cut(matrix):
            return U.conj().T @ matrix @ U

        def small(matrix):
            return cut(np.kron(wide(matrix), one))

        weight, V = np.linalg.eigh(-1j * small(circle + phase) + 0.01 * small(np.diag(odd)))
        U = U @ V
        part = dict(size=U.shape[1], basis=U, weight=np.round(weight).astype(int),
                    odd=np.round(np.diag(small(np.diag(odd))).real).astype(int), mirror=small(np.diag(mirror)),
                    time=small(time), circle=small(circle), along=cut(sum(a @ a for a in along)),
                    tilts=[(cut(sum(a @ np.kron(t, one) + np.kron(t, one) @ a for a, t in zip(along, kind))),
                            cut(sum(np.kron(t @ t, one) for t in kind))) for kind in tilts])

        def by_direction(m, kind):                           # one derivative: time, circle, out, sphere, and its tilt
            m = [wide(x) for x in m]
            return [small(m[a]) for a in (TIME, CIRCLE, OUT)] + [
                cut(sum(np.kron(m[i], one) @ a for i, a in zip(SPHERE, along))),
                cut(sum(np.kron(m[i] @ t, one) for i, t in zip(SPHERE, kind)))]

        if rank == 1:
            part["curvature"] = {name: small(m) for name, m in one_neck._curvature(1).items()}
            part["dn"] = [small(np.diag(np.isin(np.arange(6), which).astype(float))) for which in ((OUT,), SPHERE)]
            part["dphi"] = [small(np.diag(ONE[a])) for a in (OUT, CIRCLE)]
        else:
            part["curvature"] = {name: small(_whole(m, sum(np.diag(ONE[a] + ONE[b]) for a, b in PLANES[name]) / 2))
                                 for name, m in one_neck._curvature(2).items()}
            first, slope, square = one_neck._flux_terms()
            part["first"] = by_direction([_whole(m) for m in first], tilts[0]) + [small(_whole(slope)),
                                                                                 small(_whole(square))]
            second, by_lapse, by_radius, square = _second_flux()
            part["second"] = by_direction(second, tilts[0]) + [small(m) for m in (by_lapse, by_radius, square)]
            wound, bends = _wound_field()
            part["wound"] = [by_direction(wound[:, n], tilts[1]) for n in range(2)]
            part["bends"] = {name: small(m) for name, m in bends.items()}
            part["dn"] = [small(_whole(field=np.diag(x))) for x in ([1.0, 0, 0, 0], [0.0, 1, 1, 1])]
            part["metric"] = small(np.diag((np.arange(46) < 21).astype(float)))
            if vortex:
                around, bends = _vortex_field()
                part["phase"], part["around"] = small(phase), [by_direction(around[:, n], tilts[0]) for n in range(2)]
                part["phi_bends"] = {name: small(m) for name, m in bends.items()}
                part["dphi"] = [small(np.diag((np.arange(48) == a).astype(float))) for a in (46, 47)]
                trace, both = np.zeros((2, 48, 48))
                trace[:36, 46], both[42, 46], both[46, 42] = np.einsum("paa->p", TENSORS), 1, 1
                part["trace"], part["both"] = small(trace), small(both)
        parts.append(part)
    return parts


def equations(part: Dict, g: Dict, m: int, q: float, gauge: float = 1.0):
    """Coefficients of f, f' and f'' at every point. Components with one index in time are divided by i q."""
    def times(matrix, by):
        return np.asarray(by)[:, None, None] * matrix

    N, W, R, n, w, r = g["N"], g["W"], g["R"], g["dN"] / g["N"], g["dW"] / g["W"], g["dR"] / g["R"]
    one, chi, slope = np.eye(part["size"]), g["chi"], g["dchi"]
    time = times(one, 1j * q / N) + times(part["time"], n)
    circle = times(one, 1j * m / W) + times(part["circle"], w)
    if "phase" in part:
        circle = circle + times(part["phase"], 1 / W)
    sphere = times(part["along"], 1 / R ** 2)
    for (mixed, square), by in zip(part["tilts"], (r, np.cos(chi) / R)):
        sphere = sphere + times(mixed, by / R) + times(square, by ** 2)
    zero, first = -0.5 * (time @ time + circle @ circle + sphere), times(one, -0.5 * (n + w + 3 * r))
    curved = dict(zl=-g["ddN"] / N, cl=-g["ddW"] / W, zc=-n * w, zS=-n * r, cS=-w * r, lS=-g["ddR"] / R,
                  SS=(1 - g["dR"] ** 2) / R ** 2)
    zero = zero + sum(times(part["curvature"][name], value) for name, value in curved.items())
    legs = slope ** 2, (np.sin(chi) / R) ** 2                 # (d_l n)^2 and (d_i n)^2
    zero = zero + 0.5 * gauge * g["wound"] * sum(times(on, leg) for on, leg in zip(part["dn"], legs))
    if "g" in g:
        slopes = g["dg"], g["g"] / W                          # d_l phi and d_theta phi
        zero = zero + 0.5 * gauge * sum(times(on, x ** 2) for on, x in zip(part["dphi"], slopes))
    if "first" in part:
        def one_derivative(terms, strength, tilt):
            by_time, by_circle, by_out, by_sphere, by_tilt = terms
            return times(one, strength) @ (by_time @ time + by_circle @ circle + times(by_sphere, 1 / R)
                                           + times(by_tilt, tilt)), times(by_out, strength)

        f = math.sqrt(g["wound"])
        kinds = [(part["first"][:5], g["H"], r), (part["second"][:5], g["B"], r)] + [
            (terms, (1 - gauge / 2) * f * leg, np.cos(chi) / R)
            for terms, leg in zip(part["wound"], (slope, np.sin(chi) / R))]
        if "phase" in part:
            kinds += [(terms, (1 - gauge / 2) * x, 0 * x) for terms, x in zip(part["around"], slopes)]
        for kind in kinds:
            zeroth, along = one_derivative(*kind)
            zero, first = zero + zeroth, first + along
        turned, square = part["first"][5:]
        zero = zero + times(turned, g["H"] * r) + times(square, g["H"] ** 2)
        by_lapse, by_radius, square = part["second"][5:]
        zero = zero + times(by_lapse, g["B"] * n) + times(by_radius, g["B"] * r) + times(square, g["B"] ** 2)
        across = np.cos(chi) * slope / R - np.sin(chi) * r / R
        around = slope * r - np.sin(chi) * np.cos(chi) / R ** 2
        values = dict(l=g["ddchi"], z=slope * n, c=slope * w, S=around, lS=across)
        bend = f * sum(times(part["bends"][name], value) for name, value in values.items())
        zero = zero + 0.5 * bend + gauge * bend.conj().swapaxes(1, 2)
        zero = zero - 0.5 * (times(part["dn"][0], 3 * legs[1]) + times(part["dn"][1], legs[0] + 2 * legs[1]))
        zero = zero - 0.5 * g["Lambda"] * part["metric"]
        if "phase" in part:
            values = dict(l=g["ddg"], z=g["dg"] * n, c=g["dg"] * w - g["g"] / W ** 2, S=g["dg"] * r,
                          lc=(g["dg"] - g["g"] * w) / W)
            bend = sum(times(part["phi_bends"][name], value) for name, value in values.items())
            zero = zero + 0.5 * bend + gauge * bend.conj().swapaxes(1, 2)
            zero = zero + 0.5 * gauge * times(part["both"], f * slope * g["dg"]) - 0.5 * times(part["trace"], g["dU"])
            zero = zero + 0.5 * sum(times(on, x) for on, x in zip(part["dphi"], g["ddU"]))
            zero = zero - 0.5 * times(part["metric"], g["U"])
    scale = (1j * q) ** (part["odd"][None, :] - part["odd"][:, None])
    return zero * scale, first * scale, np.broadcast_to(-0.5 * one, zero.shape)


def _functions(y: np.ndarray, top: float, b: float, power: int, count: int):
    """(y / top)^power T_j(2 (y / top)^2 - 1) with two derivatives along l = b sinh y. All are smooth at the neck."""
    z, one = y / top, np.eye(count)
    t, dt, ddt = 2 * z * z - 1, 4 * z / top, 4 / top ** 2
    T, dT, ddT = (chebyshev.chebval(t, chebyshev.chebder(one, n, axis=0)).T for n in range(3))
    w = z ** power
    dw = power * z ** max(power - 1, 0) / top
    ddw = power * (power - 1) * z ** max(power - 2, 0) / top ** 2
    f = w[:, None] * T
    df = dw[:, None] * T + (w * dt)[:, None] * dT
    ddf = ddw[:, None] * T + (2 * dw * dt + w * ddt)[:, None] * dT + (w * dt * dt)[:, None] * ddT
    slope = 1 / (b * np.cosh(y))
    return f, slope[:, None] * df, (slope ** 2)[:, None] * ddf - (np.sinh(y) * b * slope ** 3)[:, None] * df


def modes(part: Dict, space: Dict, m: int, mirror: int, *, gauge: float = 1.0, points: int = 40, vectors: bool = False,
          coefficients: bool = False):
    """All lambda = q^2 of one part, from collocation between the neck and the equator.

    With ``vectors`` also the components of every mode on the neck and at the equator.
    With ``coefficients`` return eigenvalues and the full radial expansion instead.
    """
    b, top, n = space["b"], math.asinh(space["end"] / space["b"]), part["size"]
    inside = (1 + np.cos(np.pi * (np.arange(points - 1) + 0.5) / (points - 1))) / 2
    y = np.concatenate([top * np.sqrt(inside), [top]])
    powers = abs(m + part["weight"])
    f = {p: _functions(y, top, b, p, points) for p in set(powers)}
    f = [np.array([f[p][order] for p in powers]) for order in range(3)]          # (component, point, function)
    g = fields(space, b * np.sinh(y[:-1]))
    one, two = (sum(np.einsum("prc,cpj->rpcj", c, d[:, :-1]) for c, d in zip(equations(part, g, m, q, gauge), f))
                .reshape(n * (points - 1), n * points) for q in (1, 2))
    by_q2 = (two - one) / 3                                  # the equations are linear in q^2, so two values are enough
    rest = one - by_q2
    sign, unit = mirror * part["mirror"], np.eye(n)
    at_equator = (np.einsum("rc,cj->rcj", unit - sign, f[0][:, -1])
                  + b * np.einsum("rc,cj->rcj", unit + sign, f[1][:, -1])).reshape(n, -1)
    size = np.abs(rest).max(0) + np.abs(by_q2).max(0)        # differs by up to 50000, too much to mix the columns
    rest, by_q2, at_equator = rest / size, by_q2 / size, at_equator / size
    at_equator = at_equator / np.abs(at_equator).max(1)[:, None]
    allowed = np.linalg.qr(at_equator.conj().T, mode="complete")[0][:, n:]
    rest, by_q2 = rest @ allowed, by_q2 @ allowed
    row = np.abs(rest).max(1) + np.abs(by_q2).max(1)
    matrix = np.linalg.solve(-by_q2 / row[:, None], rest / row[:, None])
    if not (vectors or coefficients):
        return np.linalg.eigvals(matrix)
    values, u = np.linalg.eig(matrix)
    u = allowed @ u / size[:, None]
    u = (u / np.linalg.norm(u, axis=0)).reshape(n, points, -1)
    if coefficients:
        return values, u
    neck = np.where(powers == 0, 1.0, 0.0)[:, None] * (-1.0) ** np.arange(points)
    return values, np.einsum("cj,cjv->vc", neck, u), np.einsum("cj,cjv->vc", f[0][:, -1], u)


def _that_grow(values: np.ndarray, least: float, fastest: float) -> List[complex]:
    q = np.sqrt(values.astype(complex))
    return list(q[(q.real > least) & (np.abs(q.imag) < fastest)])


def growing(space: Dict, k: int, m: int, mirror: int, *, gauge: float = 1.0, points: int = 40, least: float = 0.01,
            reach: float = 12.0) -> Dict:
    """Growth rates of the changes of degree k with the momentum m around the circle, in units of 1 / (radius of R = 1).

    ``shapes`` are those that are left when all false modes have been taken out, as pairs of 2 J and q. ``false`` counts
    these, and ``unmatched`` those among them that were not found, which must be zero. Oscillations with
    ``|Im q|^2 > (m / W)^2 + reach^2`` are not looked at, with the circle's radius W at the equator.
    """
    fastest = math.hypot(m / space["circle"], reach)

    def found(rank, c):                                      # looks a little further, so that no partner is missed
        return [q for part in sector(k, two_J, rank, space.get("vortex", False))
                for q in _that_grow(modes(part, space, m, mirror, gauge=c, points=points), least / 2, fastest * 1.01)]

    shapes, false, unmatched = [], 0, 0
    for two_J in range(k, max(k - 5, -1), -2):
        left = found(2, gauge)
        for q in found(1, gauge) + found(1, 2.0):
            near = min(range(len(left)), key=lambda i: abs(left[i] - q), default=None)
            if near is not None and abs(left[near] - q) < 0.003 * (1 + abs(q)):
                left.pop(near)
            elif q.real > least and abs(q.imag) < fastest:
                unmatched += 1
            false += 1
        shapes += [(two_J, complex(q)) for q in left if q.real > least and abs(q.imag) < fastest]
    return dict(shapes=shapes, false=false, unmatched=unmatched)


def true_changes(space: Dict, k: int, m: int, mirror: int, *, reach: float = 2.0, points=(40, 50)) -> np.ndarray:
    """lambda = q^2 of the changes with |lambda| < ``reach``^2, also of those that do not grow. The largest comes first.

    These are the values found on both grids, on the first with c = 1 and on the second with c = 3, without those of a
    violated gauge condition. Changes of the two potentials alone are not taken out. They only oscillate.
    """
    def found(rank, c, n):
        values = np.concatenate([modes(part, space, m, mirror, gauge=c, points=n)
                                 for two_J in range(k, max(k - 5, -1), -2)
                                 for part in sector(k, two_J, rank, space.get("vortex", False))])
        return list(values[np.abs(values) < 1.1 * reach ** 2])

    def take(z, values):                                     # takes the partner of z out of the list
        near = min(range(len(values)), key=lambda i: abs(values[i] - z), default=None)
        if near is None or abs(values[near] - z) > 1e-4 * (0.1 * space["b"] ** 2 + abs(z)):
            return False
        return values.pop(near) is not None

    other = found(2, 3.0, points[1])
    both = [z for z in found(2, 1.0, points[0]) if take(z, other)]
    for z in found(1, 2.0, points[1]):
        take(z, both)
    both = np.array([z for z in both if abs(z) < reach ** 2], complex)
    return both[np.argsort(-both.real)]


def what_moves(space: Dict, *, gauge: float = 1.0, points: int = 40, slowest: float = 1.0) -> List[Dict]:
    """The slow changes that keep the sphere, the circle and the equality of the two halves, |q|^2 < ``slowest``.

    ``circle`` is d ln W at the equator and ``neck`` is d ln b, both for a change of ln R at the equator by 1.
    """
    part, = (p for p in sector(0, 0, 2, space.get("vortex", False)) if p["size"] > 3)
    values, neck, equator = modes(part, space, 0, 1, gauge=gauge, points=points, vectors=True)

    def length(components, a):                               # half of h_aa
        return np.einsum("p,p", (components @ part["basis"].T)[:36], TENSORS[:, a, a]) / 2

    out = []
    for i in np.argsort(-values.real):
        if 1e-7 < abs(values[i]) < slowest:
            volume = length(equator[i], SPHERE[0])
            out.append(dict(rate2=complex(values[i]), circle=complex(length(equator[i], CIRCLE) / volume),
                            neck=complex(length(neck[i], SPHERE[0]) / volume)))
    return out
