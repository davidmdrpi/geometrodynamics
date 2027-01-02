"""Small bumps and waves of a closed space that moves with a wave packet inside. All fields change at once.

``closed_shapes`` treats the space at rest and empty. Here the round space may move in any way that solves its equations,
and it may contain the packet of waves/loaded_space.py. The action is

    S = int sqrt(-g) { R/2 - Lambda - H^2/24 - F^2/4 - f |dn|^2/2 - |d phi|^2/2 - U(|phi|)
                       + K [ -(d chi)^2/2 - mu chi^2/2 - G^2/12 - m^2 C^2/4 + chi *(G ^ H) ] },      G = dC,

with K = 3/16. H and F are the two magnetic fluxes, n is the wound field in the volume, phi the vortex field around the
circle, chi the wave and C the massive two-form whose lowest oscillation is the detector. For a round space these are the
equations of ``Packet``, where Pi = R^3 G_(t x circle) + h chi is the electric flux of C.

The module builds the part of S that is quadratic in all changes. There are 70 of them at every point: h_ab (21),
b_ab (15) for H, a_a (6) for F, x (4) for n, y (2) for phi, u (1) for chi, c_ab (15) for C and s_a (6). Indices stand
for the orthonormal frame (time, circle, out, sphere), all below. The last ones are a helper (Stueckelberg): C has a mass,
so nothing in its equations can be chosen freely. With C + ds / m in place of C everywhere, c and s can change together
without any effect, like the potentials of the other fields, and nothing else changes. The gauge conditions
nabla^b (h_ab - g_ab h/2) = ..., nabla^a b_ab = nabla^a a_a = nabla^a s_a = 0 and nabla^a c_ab = -m s_b enter as squares.

These conditions leave false changes: new coordinates and potentials, and violated conditions. On a moving space they can
grow like any other wave. So the conditions have a damping, as in numerical relativity, which leaves the true changes
alone. ``Moving`` follows all changes in time.

At one point the quadratic part is a polynomial of degree 2 in ``BETA``, the strengths of the fields. The slopes of the
frame enter as factors. So the large matrices are built once for all times.
"""

from __future__ import annotations

import functools
import itertools
import math
from typing import Dict, List

import numpy as np
from scipy.linalg import null_space

from geometrodynamics.bulk import neck_shapes as one_neck
from geometrodynamics.bulk.closed_shapes import _functions
from geometrodynamics.bulk.neck_shapes import CIRCLE, EPSILON, OUT, SPHERE, TENSORS, TIME
from geometrodynamics.bulk.smooth_neck import GRAVITY as K

COUNT = 70
_ROOT = math.sqrt(15)                                             # Gauss method with three stages, of sixth order
GAUSS = 0.5 - _ROOT / 10, 0.5, 0.5 + _ROOT / 10                  # the points of a time step where ``Moving`` looks
STAGES = np.array([[5 / 36, 2 / 9 - _ROOT / 15, 5 / 36 - _ROOT / 30],
                   [5 / 36 + _ROOT / 24, 2 / 9, 5 / 36 - _ROOT / 24],
                   [5 / 36 + _ROOT / 30, 2 / 9 + _ROOT / 15, 5 / 36]])
WEIGHTS = np.array([5, 8, 5]) / 18
H_, B_, A_, X_, Y_, U_, C_, S_ = (slice(0, 21), slice(21, 36), slice(36, 42), slice(42, 46), slice(46, 48), slice(48, 49),
                                  slice(49, 64), slice(64, 70))
ETA = np.diag([-1.0, 1, 1, 1, 1, 1])
BETA = ("one electric three two_x two_t c_t c_x chi_t chi_x chi n_t n_x n_sphere phi_t phi_x phi_circle "
        "potential dU ddU dU_g").split()
FLIP = np.where(np.arange(6) == OUT, -1.0, 1.0)
_PAIR = np.einsum("pab,a,b,pab->p", TENSORS, FLIP, FLIP, TENSORS)
MIRROR = np.concatenate([_PAIR, -FLIP, [-1, 1, 1, 1, 1, 1], [1], -_PAIR[21:], -FLIP])


def _levi_civita() -> np.ndarray:
    """epsilon^(abcdef) with the order (time, out, circle, sphere) positive"""
    e = np.zeros((6,) * 6)
    for p in itertools.permutations(range(6)):
        e[tuple(p)] = round(np.linalg.det(np.eye(6)[list(p)]))
    return e / e[TIME, OUT, CIRCLE, 3, 4, 5]


def _fields():
    """What every one of the 70 components means, as tensors with lower indices"""
    h, b, c = (np.zeros((COUNT, 6, 6)) for _ in range(3))
    h[H_], b[B_], c[C_] = TENSORS[:21], TENSORS[21:], TENSORS[21:]
    a, x, y, u, s = (np.zeros((COUNT, n)) for n in (6, 4, 2, 1, 6))
    a[A_], x[X_], y[Y_], u[U_], s[S_] = np.eye(6), np.eye(4), np.eye(2), 1, np.eye(6)
    return dict(h=h, b=b, a=a, x=x, y=y, u=u[:, 0], c=c, s=s)


PARTS = _fields()


def _up(t: np.ndarray, *axes) -> np.ndarray:
    """Raises indices, which only changes the sign of the time components"""
    for axis in axes:
        t = t * np.diag(ETA).reshape([-1 if i == axis % t.ndim else 1 for i in range(t.ndim)])
    return t


class _Local:
    """Vectors of 7 x 70 numbers: the changes and their six covariant derivatives. Only some of them enter each term."""

    def __init__(self):
        def value(t):
            return np.concatenate([t] + [0 * t] * 6)

        def slope(t):                                       # index a of the derivative comes first after the component
            out = np.zeros((7 * COUNT, 6) + t.shape[1:])
            for a in range(6):
                out[(a + 1) * COUNT:(a + 2) * COUNT, a] = t
            return out
        self.v = {name: value(t) for name, t in PARTS.items()}
        self.d = {name: slope(t) for name, t in PARTS.items()}
        db, da, dc, ds = (self.d[name] for name in "bacs")

        def curl(d):
            return d + np.einsum("pabc->pbca", d) + np.einsum("pabc->pcab", d)
        self.H, self.G, self.F = curl(db), curl(dc), da - np.swapaxes(da, 1, 2)
        self.S = ds - np.swapaxes(ds, 1, 2)
        self.rows = {name: np.flatnonzero(np.abs(x.reshape(len(x), -1)).sum(1) + (np.arange(len(x)) < 21))
                     for name, x in dict(H=self.H, G=self.G, F=self.F, c=self.v["c"] + self.S, x=self.d["x"], y=self.d["y"],
                                         u=self.d["u"]).items()}


def _dot(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Matrix of the symmetric form x(first) y(second), all indices but the first contracted with eta"""
    m = _up(x, *range(1, x.ndim)).reshape(len(x), -1) @ y.reshape(len(y), -1).T
    return (m + m.T) / 2


def _spread(rows: np.ndarray, part: np.ndarray) -> np.ndarray:
    out = np.zeros((7 * COUNT, 7 * COUNT))
    out[np.ix_(rows, rows)] = part
    return out


def _pairs(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """x(first) y(second) + y(first) x(second), contracted over everything else without eta"""
    m = x.reshape(len(x), -1) @ y.reshape(len(y), -1).T
    return m + m.T


def _square(h: np.ndarray, two: np.ndarray, own: np.ndarray, first_X: np.ndarray, whole: np.ndarray, p: int):
    """sqrt(g) g^aa' .. s_a.. s_a'.. to second order, without the part where h enters twice through two indices of s

    ``two`` is s_a.. s_b^.. , ``first_X`` is X_a.. s_b^.. ``whole`` is X.. s^.. and ``own`` is X.. X^.. , where X is the
    change of s."""
    hh, trace = _up(h, 1, 2), np.einsum("pab,ab->p", h, ETA)
    both, square = np.einsum("pab,ab->p", hh, two), np.einsum("ab,ab", two, ETA)
    out = own + _pairs(trace[:, None], whole[:, None]) / 2 - p * _pairs(hh, first_X)
    out = out + (np.outer(trace, trace) / 8 - _dot(h, h) / 4) * square - p / 4 * _pairs(trace[:, None], both[:, None])
    return out + p / 2 * _pairs(np.einsum("pac,ab->pbc", hh, two), np.einsum("qcb->qbc", _up(h, 2)))


def _form_energy(L: _Local, name: str, background: np.ndarray, mass: float = 0.0) -> np.ndarray:
    """Second-order part of sqrt(g) F^2 for the p-form ``name``. For "c" this is mass C + ds"""
    rows, p = L.rows[name], background.ndim
    X = (mass * L.v["c"] + L.S if name == "c" else getattr(L, name))[rows]
    h, rest = L.v["h"][rows], "cdef"[:p - 1]
    up = _up(background, *range(1, p))
    out = _square(h, np.einsum(f"a{rest},b{rest}->ab", up, background), _dot(X, X), np.einsum(f"qa{rest},b{rest}->qab", X, up),
                  X.reshape(len(rows), -1) @ _up(background, *range(p)).ravel(), p)
    less = "ef"[:p - 2]
    four = np.einsum(f"ac{less},bd{less}->abcd", _up(background, *range(2, p)), background)
    hh = _up(h, 1, 2)
    return _spread(rows, out + p * (p - 1) / 4 * _pairs(hh, np.einsum("qcd,abcd->qab", hh, four)))


def _slopes_energy(L: _Local, name: str, background: np.ndarray) -> np.ndarray:
    """Second-order part of sqrt(g) g^ab s_a . s_b for the slopes s_a of the field ``name``"""
    rows = L.rows[name]
    D = L.d[name][rows].reshape(len(rows), 6, -1)
    return _spread(rows, _square(L.v["h"][rows], background @ background.T, _pairs(_up(D, 1), D) / 2,
                                 np.einsum("qan,bn->qab", D, background),
                                 np.einsum("qan,an->q", _up(D, 1), background), 1))


def _background(beta: np.ndarray) -> Dict:
    """The tensors that belong to a list ``beta``"""
    s = dict(zip(BETA, beta))
    H, G = np.zeros((6, 6, 6)), np.zeros((6, 6, 6))
    H[3:, 3:, 3:] = s["three"] * EPSILON
    for p in itertools.permutations(range(3)):
        i = [(TIME, OUT, CIRCLE)[j] for j in p]
        G[tuple(i)] = s["electric"] * round(np.linalg.det(np.eye(3)[list(p)]))
    F, C = np.zeros((6, 6)), np.zeros((6, 6))
    for t, x, out in ((s["two_t"], s["two_x"], F), (s["c_t"], s["c_x"], C)):
        out[TIME, CIRCLE], out[CIRCLE, TIME], out[OUT, CIRCLE], out[CIRCLE, OUT] = t, -t, x, -x
    n, phi, wave = np.zeros((6, 4)), np.zeros((6, 2)), np.zeros((6, 1))
    n[TIME, 0], n[OUT, 0] = s["n_t"], s["n_x"]
    for j, i in enumerate(SPHERE):
        n[i, 1 + j] = s["n_sphere"]
    phi[TIME, 0], phi[OUT, 0], phi[CIRCLE, 1] = s["phi_t"], s["phi_x"], s["phi_circle"]
    wave[TIME, 0], wave[OUT, 0] = s["chi_t"], s["chi_x"]
    return dict(s, H=H, G=G, F=F, C=C, n=n, phi=phi, wave=wave)


def _ricci(g: Dict, mu: float, m2: float) -> np.ndarray:
    """Ricci tensor of the round space from Einstein's equations, quadratic in ``beta``"""
    def part(x, p, strength):                              # strength F^2, with D - 2 = 4
        rest = "cdef"[:p - 1]
        two = np.einsum(f"a{rest},b{rest}->ab", _up(x, *range(1, p)), x)
        return 2 * strength * (p * two - (p - 1) / 4 * np.einsum("ab,ab", two, ETA) * ETA)
    out = part(g["H"], 3, 1 / 24) + part(g["F"], 2, 1 / 4) + K * part(g["G"], 3, 1 / 12)
    for x, strength in ((g["n"], 1), (g["phi"], 1), (g["wave"], K)):
        out = out + strength * x @ x.T
    # potentials and the mass of C. A term -V gives V g / 2, a term -m^2 C^2 / 4 as above but without its slope
    two = np.einsum("ac,bc->ab", _up(g["C"], 1), g["C"])
    square = np.einsum("ab,ab", two, ETA)
    out = out + K * m2 * (two - square * ETA / 4 + square * ETA / 8)
    return out + ETA * (g["potential"] * g["one"] + K * mu * g["chi"] ** 2 / 2) / 2


def _shift(L: _Local, g: Dict) -> np.ndarray:
    """A part of the gauge condition for h that makes false changes vibrate faster. It is linear in the background.

    A turn of the field n in its target is a change without any effect. It must fulfill the conditions as it is, so x
    does not enter here."""
    return (np.einsum("pcd,bcd->pb", _up(L.v["b"], 1, 2), g["H"]) / 2 + np.einsum("pc,bc->pb", _up(L.v["a"], 1), g["F"])
            + np.einsum("pn,bn->pb", L.v["y"], g["phi"]) + K * np.outer(L.v["u"], g["wave"]))


@functools.lru_cache(None)
def _pieces(gauge: float | None = 2.0):
    """Blocks of twice the quadratic Lagrangian as a function of ``beta``. ``one`` = 1 is among the strengths.

    Returns slopes with slopes (constant, and times chi), slopes with values (times one beta each), and values with
    values for pairs of betas, each for the parts without a parameter, with mu, with m^2 and with 1 / wound.
    With ``gauge`` = None the squares of the gauge conditions are left out."""
    L, n = _Local(), COUNT
    h, dh = L.v["h"], L.d["h"]
    trace, dtrace = np.einsum("pab,ab->p", h, ETA), np.einsum("pcab,ab->pc", dh, ETA)
    div = np.einsum("pcab,ca->pb", dh, ETA)
    x, y, u = L.v["x"], L.v["y"], L.v["u"]
    fixed = (-_dot(dh, dh) / 4 + _dot(dtrace, dtrace) / 4 - _dot(dtrace, div) / 2
             + _dot(dh, np.einsum("pabc->pcba", dh)) / 2)
    if gauge is not None:
        g = np.einsum("pcab,ca->pb", L.d["b"], ETA)
        fixed = fixed - _dot(g, g) / 2
        for name, strength in (("a", 1), ("s", K)):
            g = np.einsum("pca,ca->p", L.d[name], ETA)
            fixed = fixed - strength * np.outer(g, g)
    epsilon, volume = _levi_civita(), np.outer(trace, trace) / 8 - _dot(h, h) / 4
    hh, up2 = _up(h, 1, 2), _up(h, 2)

    def whole(beta, mu=0.0, mass=0.0, unwound=0.0):
        g = _background(beta)
        ricci = _ricci(g, mu, mass ** 2)
        bent = np.einsum("pab,ab->p", hh, ricci)
        out = fixed + volume * np.einsum("ab,ab", ricci, ETA) - _pairs(trace[:, None], bent[:, None]) / 4
        out = out + _pairs(np.einsum("pac,ab->pbc", hh, ricci), np.einsum("qcb->qbc", up2)) / 2
        out = out - _form_energy(L, "H", g["H"]) / 12 - _form_energy(L, "F", g["F"]) / 2
        out = out - K * _form_energy(L, "G", g["G"]) / 6
        out = out - _slopes_energy(L, "x", g["n"]) - _slopes_energy(L, "y", g["phi"])
        out = out - K * _slopes_energy(L, "u", g["wave"])
        out = out - K * _form_energy(L, "c", mass * g["C"], mass) / 2
        if unwound:
            along = np.einsum("pn,an->pa", x, g["n"])
            out = out + unwound * (x @ x.T * np.einsum("an,an", _up(g["n"], 0), g["n"]) - _dot(along, along))
        out = out - 2 * volume * (g["potential"] * g["one"] + K * mu * g["chi"] ** 2 / 2)
        out = out - _pairs(trace[:, None], y[:, :1]) * g["dU"] * g["one"] / 2
        out = out - (np.outer(y[:, 0], y[:, 0]) * g["ddU"] + np.outer(y[:, 1], y[:, 1]) * g["dU_g"]) * g["one"]
        out = out - K * mu * (_pairs(trace[:, None], u[:, None]) * g["chi"] * g["one"] / 2
                              + np.outer(u, u) * g["one"] ** 2)
        to_H = np.einsum("abcdef,def->abc", epsilon, g["H"]) / 36
        to_G = np.einsum("abcdef,abc->def", epsilon, g["G"]) / 36
        drive = np.einsum("pabc,abc->p", L.G, to_H) + np.einsum("pdef,def->p", L.H, to_G)
        out = out + K * _pairs(u[:, None], drive[:, None]) + K * g["chi"] * wedge
        if gauge is None:
            return out
        G = div - dtrace / 2 - gauge * _shift(L, g)
        G_c = np.einsum("pcab,ca->pb", L.d["c"], ETA) + mass * L.v["s"]
        return out - _dot(G, G) / 2 - K * _dot(G_c, G_c)

    wedge = np.einsum("pabc,abcdef->pdef", L.G, epsilon, optimize=True).reshape(7 * n, -1) @ L.H.reshape(7 * n, -1).T
    wedge = (wedge + wedge.T) / 36
    unit = np.eye(len(BETA))
    out = []
    parts = {                                                       # what goes with 1, mu, m, m^2 and 1 / wound
        "all": (whole, BETA), "mu": (lambda b: whole(b, mu=1.0) - whole(b), ("one", "chi")),
        "m": (lambda b: (whole(b, mass=1.0) - whole(b, mass=-1.0)) / 2, ("c_t", "c_x")),
        "m2": (lambda b: (whole(b, mass=1.0) + whole(b, mass=-1.0)) / 2 - whole(b), ("one", "c_t", "c_x")),
        "unwound": (lambda b: whole(b, unwound=1.0) - whole(b), ("n_t", "n_x", "n_sphere"))}
    for part, which in parts.values():
        active = [BETA.index(b) for b in which]
        nothing = part(0 * unit[0])
        plus, minus = ({i: part(s * unit[i]) for i in active} for s in (1, -1))
        linear = {i: (plus[i] - minus[i]) / 2 for i in active}
        square = {(i, i): (plus[i] + minus[i]) / 2 - nothing for i in active}
        for i in active:
            for j in active:
                if j < i:
                    square[j, i] = part(unit[i] + unit[j]) - plus[i] - plus[j] + nothing
        out.append((nothing, linear, {key: m for key, m in square.items() if np.abs(m).max() > 1e-12}))
    return out


@functools.lru_cache(None)
def _conditions(gauge: float, mass: float):
    """The gauge conditions F(change) = 0 and the part Q of their damping, as rows for the 7 x 70 numbers of a point.

    Returns [(strength, F without a background, {beta: F}, Q)], where twice the action has -strength F^2 / 2.

    With damping F^2 becomes F(-) times F(+), where F(+) = F - rate Q and F(-) = F + rate Q. Changes of coordinates and
    potentials then obey F(+) = 0, and violated conditions obey the adjoint of F(-). Both die out. Nothing changes for
    solutions with F(+) = 0."""
    L = _Local()
    dtrace = np.einsum("pcab,ab->pc", L.d["h"], ETA)
    shift = {beta: -gauge * _shift(L, _background(row)) for beta, row in zip(BETA, np.eye(len(BETA)))}
    shift = {beta: F for beta, F in shift.items() if np.abs(F).max() > 0}
    out = [(1.0, np.einsum("pcab,ca->pb", L.d["h"], ETA) - dtrace / 2, shift, L.v["h"][:, TIME])]
    for name, strength, more in (("b", 1.0, {}), ("c", 2 * K, {"one": mass * L.v["s"]})):
        out.append((strength, np.einsum("pcab,ca->pb", L.d[name], ETA), more, L.v[name][:, TIME]))
    for name, strength in (("a", 2.0), ("s", 2 * K)):
        out.append((strength, np.einsum("pca,ca->p", L.d[name], ETA)[:, None], {}, L.v[name][:, TIME, None]))
    return out


def _plane(a: int, b: int) -> np.ndarray:
    """The frame's turn when one goes along a: out of time it is a boost"""
    out = one_neck._plane(a, b)
    return -np.abs(out) if TIME in (a, b) else out


def _on_all(turn: np.ndarray, target: np.ndarray) -> np.ndarray:
    """Matrix of a small turn of the frame (and of that of n) for all 70 components"""
    out = np.zeros((COUNT, COUNT))
    for name, block in (("h", H_), ("b", B_), ("c", C_)):
        t = PARTS[name][block]
        out[block, block] = np.einsum("pab,qab->pq", t, np.einsum("ac,qcb->qab", turn, t) + np.einsum("bc,qac->qab", turn, t))
    out[A_, A_], out[S_, S_], out[X_, X_] = turn, turn, target
    return out


class Shapes:
    """Changes of the degree k with the total spin J and the momentum m around the circle, for one ``mirror``.

    J = k/2, k/2 - 1 and k/2 - 2 are the scalar, vector and tensor harmonics of the sphere.

    ``operators`` take the components to their derivatives, each for one slope of the frame. ``table`` holds the
    products that the quadratic Lagrangian needs as small matrices, with the factor that belongs to each."""

    def __init__(self, k: int, two_J: int, m: int, mirror: int, parameters, gauge: float | None = 2.0):
        self.k, self.two_J, self.m, self.mirror, self.parameters = k, two_J, m, mirror, parameters
        # a uniform turn of n in its target, or of the space and n together
        self.turns = m == 0 and (k, two_J, mirror) in ((1, 1, -1), (2, 0, 1))
        functions, one, J, count = one_neck._spin(k / 2), np.eye(k + 1), two_J / 2, COUNT
        none6, none4 = np.zeros((6, 6)), np.zeros((4, 4))
        turns = [_on_all(np.block([[np.zeros((3, 6))], [np.zeros((3, 3)), EPSILON[i].T]]),
                         np.block([[np.zeros((1, 4))], [np.zeros((3, 1)), EPSILON[i].T]])) for i in range(3)]
        on_target = []
        for n in range(3):
            t = none4.copy()
            t[1 + n, 0], t[0, 1 + n] = 1, -1
            on_target.append(_on_all(none6, t))
        phase = np.zeros((count, count))
        phase[47, 46], phase[46, 47] = 1, -1
        total = [np.kron(1j * turns[i], one) + np.kron(np.eye(count), functions[i]) for i in range(3)]
        whole = np.eye(count * (k + 1))
        self.basis = U = null_space(np.vstack([sum(t @ t for t in total) - J * (J + 1) * whole, total[2] - J * whole]),
                                    rcond=1e-10)
        circle = _on_all(_plane(CIRCLE, OUT), none4)

        def cut(matrix):
            return U.conj().T @ np.kron(matrix, one) @ U

        in_time = (np.arange(6) == TIME).astype(float)
        mixed = np.einsum("pab,ab->p", TENSORS[21:] ** 2, np.abs(in_time[:, None] - in_time))
        odd = np.concatenate([np.einsum("pab,ab->p", TENSORS ** 2, np.abs(in_time[:, None] - in_time)), in_time,
                              np.zeros(7), 1 - mixed, 1 - in_time])                   # changes that turn around with time at rest
        weight, V = np.linalg.eigh(-1j * cut(circle + phase) + 0.01 * cut(np.diag(odd)))
        self.basis = U = U @ V
        self.size, self.weight = U.shape[1], np.round(weight).astype(int)
        self.flip, self.odd = cut(np.diag(MIRROR)), np.round(np.diag(cut(np.diag(odd))).real).astype(int)

        def place(terms):                                   # {direction: matrix on components x functions}
            out = np.zeros((7, count, k + 1, self.size), complex)
            for a, matrix in terms.items():
                out[a + 1] = (matrix @ U).reshape(count, k + 1, self.size)
            return out

        def turn(a, b):
            return np.kron(_on_all(_plane(a, b), none4), one)

        value = place({})
        value[0] = U.reshape(count, k + 1, self.size)
        self.operators = ops = {
            "value": value, "t": place({TIME: whole}), "x": place({OUT: whole}),
            "circle": place({CIRCLE: 1j * m * whole + np.kron(phase, one)}),
            "W_x": place({CIRCLE: turn(CIRCLE, OUT)}), "W_t": place({CIRCLE: turn(CIRCLE, TIME)}),
            "N_x": place({TIME: turn(TIME, OUT)}), "N_t": place({OUT: turn(OUT, TIME)}),
            "sphere": place({i: np.kron(np.eye(count), -2j * functions[n]) + np.kron(turns[n], one)
                             for n, i in enumerate(SPHERE)}),
            "R_x": place({i: turn(i, OUT) for i in SPHERE}), "R_t": place({i: turn(i, TIME) for i in SPHERE}),
            "target": place({i: np.kron(on_target[n], one) for n, i in enumerate(SPHERE)})}
        flat = {name: o.reshape(7 * count, -1) for name, o in ops.items()}
        whole_space = {name: o.reshape(7 * count * (k + 1), -1).conj().T for name, o in ops.items()}
        slopes, table = [name for name in ops if name != "value"], {}

        def add(key, left, matrix, right):
            part = whole_space[left] @ (matrix @ flat[right]).reshape(7 * count * (k + 1), -1)
            if np.abs(part).max() > 1e-12:
                table[key] = table.get(key, 0) + part

        def blocks(matrix):                                 # slopes with slopes, slopes with values, values with values
            ss, sv, vv = matrix.copy(), matrix.copy(), matrix.copy()
            ss[:count], ss[:, :count], vv[count:], vv[:, count:], sv[:count], sv[:, count:] = 0, 0, 0, 0, 0, 0
            return ss, sv, vv

        mu, m2, unwound = parameters
        scale = (1.0, mu, math.sqrt(m2), m2, unwound)
        for (const, linear, square), by in zip(_pieces(gauge), scale):
            ss, sv, vv = blocks(const)
            if np.abs(ss).max() > 1e-12:
                for a in slopes:
                    for b in slopes:
                        add((a, b, "one", "one"), a, by * ss, b)
            add(("value", "value", "one", "one"), "value", by * vv, "value")
            for a in slopes if np.abs(sv).max() > 1e-12 else ():
                add((a, "value", "one", "one"), a, by * sv, "value")
            for i, matrix in linear.items():
                if np.abs(matrix).max() < 1e-12:
                    continue
                ss, sv, vv = blocks(matrix)
                add(("value", "value", BETA[i], "one"), "value", by * vv, "value")
                for a in slopes:
                    add((a, "value", BETA[i], "one"), a, by * sv, "value")
                    for b in slopes if np.abs(ss).max() > 1e-12 else ():
                        add((a, b, BETA[i], "one"), a, by * ss, b)
            for (i, j), matrix in square.items():
                add(("value", "value", BETA[i], BETA[j]), "value", by * matrix, "value")
        self.table = {key: part for key, part in table.items() if np.abs(part).max() > 1e-12}
        table = {}
        for strength, F, shift, Q in _conditions(gauge, math.sqrt(m2)) if gauge is not None else ():
            metric = ETA if Q.shape[1] == 6 else np.eye(1)
            with_Q = strength / 2 * (F @ metric @ Q.T)
            for a in slopes:
                add((a, "value", "damping", "one"), a, with_Q, "value")
                add(("value", a, "damping", "one"), "value", -with_Q.T, a)
            for beta, G in shift.items():
                part = strength / 2 * (G @ metric @ Q.T)
                add(("value", "value", "damping", beta), "value", part - part.T, "value")
            add(("value", "value", "damping", "damping"), "value", strength / 2 * (Q @ metric @ Q.T), "value")
        self.damping = {key: part for key, part in table.items() if np.abs(part).max() > 1e-12}


def numbers(model, y: np.ndarray, v: np.ndarray, damping: float = 0.0) -> Dict[str, np.ndarray]:
    """The frame and ``BETA`` at the nodes of a round space that moves, for a state of waves/loaded_space.py.

    ``damping`` is the rate (per unit of the time t) at which false changes die out."""
    s, w, r, angle = y[:4]
    st, wt, rt, ct, zt, _, pt, bt = v
    d = model.derivatives(y)[0]
    A, W, R = model.N * np.exp(s), model.W * np.exp(w), model.R * np.exp(r)
    N_x, W_x, R_x = model.a + d[0], model.w + d[1], model.r + d[2]
    j, jx, jt = model.increments(y, v)
    g, chi = model.g + j, model.chi + angle
    F, scale = np.sqrt(model.F), model.alpha * 4
    vev2, three = model.p["vev"] ** 2, model.aH / R ** 3
    one = np.ones_like(A)
    return dict(A=A, volume=A * A * W * R ** 3, N_x=N_x / A, N_t=st / A, W_x=W_x / A, W_t=wt / A, R_x=R_x / A,
                R_t=rt / A, circle=1 / W, sphere=1 / R, target=np.cos(chi) / R, t=1 / A, x=1 / A, value=one, one=one,
                three=three, electric=y[7] / R ** 3 - three * y[6],
                two_x=(model.B + model.W * (d[4] + 2 * model.w * y[4])) * np.exp(-w) / A,
                two_t=model.W * zt * np.exp(-w) / A,
                c_t=-d[7] / (model.m2 * R ** 3 * A), c_x=-bt / (model.m2 * R ** 3 * A),
                chi=y[6], chi_t=pt / A, chi_x=d[6] / A, n_t=F * ct / A, n_x=F * (model.c + d[3]) / A,
                n_sphere=F * np.sin(chi) / R, phi_t=jt / A, phi_x=(model.gx + jx) / A, phi_circle=g / W,
                potential=model.L + model.alpha * (g * g - vev2) ** 2, dU=scale * g * (g * g - vev2),
                ddU=scale * (3 * g * g - vev2), dU_g=scale * (g * g - vev2)) | dict(damping=damping / A)


class Net:
    """The changes of one ``Shapes`` as sums of smooth functions between the neck and the equator. Weak form."""

    def __init__(self, shapes: Shapes, model, count: int = 26):
        self.shapes, self.model, self.count = shapes, model, count
        b, size = model.p["b"], shapes.size
        top = math.asinh(model.p["end"] / b)
        y = np.arcsinh(model.ell / b)
        powers = abs(shapes.m + shapes.weight)
        f = {p: _functions(np.append(y, top), top, b, p, count)[:2] for p in set(powers)}
        norm = {p: np.sqrt((f[p][0][:-1] ** 2 * model.integral[:, None]).sum(0)) for p in f}
        self.f = np.array([f[p][0][:-1] / norm[p] for p in powers])                            # component, node, function
        self.df = np.array([f[p][1][:-1] / norm[p] * model.N[:, None] for p in powers])        # d/dx
        end = np.array([f[p][0][-1] / norm[p] for p in powers])
        odd = (np.eye(size) - shapes.mirror * shapes.flip) / 2                                 # vanishes at the equator
        self.allowed = null_space(np.einsum("rc,cj->rcj", odd, end).reshape(size, -1), rcond=1e-9)
        # coordinate measure of Radial.integral is W R^3 dx
        self.measure = model.integral / (model.W * model.R ** 3)

    def strengths(self, g: Dict[str, np.ndarray]) -> np.ndarray:
        """The factor of every matrix of ``shapes`` at every node, for one background or for many (last axis)"""
        out = []
        for a, b, i, j in self.shapes.table:
            # a slope with a value stands for its mirror image too, and S is made hermitian in ``assemble``
            twice = 2 if (a == "value") != (b == "value") and not {a, b} & {"t", "x"} else 1
            out.append(twice * g["volume"] * g[a] * g[b] * g[i] * g[j])
        for a, b, i, j in self.shapes.damping:
            out.append(g["volume"] * g[a] * g[b] * g[i] * g[j])
        return np.array(out)

    def assemble(self, strengths: np.ndarray, basis: np.ndarray | None = None):
        """M, G, back and S, for all allowed functions or for the combinations of them in ``basis``.

        The equations are d/dt (M dc/dt + G c) = back dc/dt - S c. Without damping back is the adjoint of G, and the
        quadratic Lagrangian is (c_t* M c_t + 2 Re c_t* G c - c* S c) / 2."""
        n, C = self.shapes.size, self.allowed if basis is None else self.allowed @ basis
        C = C.reshape(n, self.count, -1)
        f, df = (np.einsum("cpj,cjn->pcn", x, C) for x in (self.f, self.df))

        def forms(table, strengths):
            kinds = {}
            for row, (a, b, _, _) in enumerate(table):
                kinds.setdefault("".join(o if o in "tx" else "0" for o in (a, b)), []).append(row)
            tables = list(table.values())

            def form(kind):
                rows = kinds.get(kind)
                if rows is None:
                    return np.zeros((C.shape[2],) * 2, complex)
                local = np.tensordot(strengths[rows] * self.measure, np.array([tables[i] for i in rows]), (0, 0))
                left, right = (df if o == "x" else f for o in kind)
                return np.tensordot(left.conj(), local @ right, ((0, 1), (0, 1)))
            return form

        split = len(self.shapes.table)
        form, extra = forms(self.shapes.table, strengths[:split]), forms(self.shapes.damping, strengths[split:])
        M, S, mixed = form("tt"), -form("xx") - form("00"), form("x0")
        S = S - mixed - mixed.conj().T
        M, G, S = (M + M.conj().T) / 2, form("tx") + form("t0"), (S + S.conj().T) / 2
        return M, G + extra("t0"), G.conj().T + extra("0t"), S - extra("00") - extra("x0") - extra("0x")

    def matrices(self, g: Dict[str, np.ndarray]):
        """M, G, back and S for the background ``g``"""
        return self.assemble(self.strengths(g))


def _flow(M, G, back, S):
    """The matrix A of d(c, p)/dt = A (c, p), where p = M dc/dt + G c"""
    inverse = np.linalg.inv(M)
    return np.block([[-inverse @ G, inverse], [-back @ inverse @ G - S, back @ inverse]])


def _modes(matrices, accept):
    """Frequencies, vectors (c, p) and their inverse, for the modes that ``accept`` chooses by their frequency"""
    values, X = np.linalg.eig(_flow(*matrices))
    omega = 1j * values
    keep = np.flatnonzero(accept(omega))
    keep = keep[np.argsort(omega.real[keep])]
    return omega[keep], X[:, keep], np.linalg.inv(X)[keep]


def _action(X: np.ndarray) -> np.ndarray:
    """Action of the waves (c, p). It has the sign of their energy, and no change of coordinates has any."""
    n = len(X) // 2
    norm = np.einsum("nv,nv->v", X[:n].conj(), X[n:])
    return (1j * (norm - norm.conj())).real


def at_rest(net: Net, reach: float, damping: float = 6.0) -> List[tuple]:
    """(frequency, action of its wave with |c| = 1) of all true vibrations of the space at rest below ``reach``.

    A frequency with a positive imaginary part grows. Changes that die out are false, because true ones conserve their
    action, and are left out. So are the uniform turns of the field n, if the sector has them: the two slowest modes.
    The space at rest with a packet's mean stress solves the equations only to first order in that stress, so that the
    frequencies there still depend a little on the damping."""
    none = np.zeros((8, len(net.model.ell)))
    g = numbers(net.model, getattr(net.model, "still", none), none, damping)
    omega, X, _ = _modes(net.matrices(g), lambda w: (np.abs(w.real) < reach) & (w.imag > -1e-3))
    action = _action(X) / np.linalg.norm(X[:len(X) // 2], axis=0) ** 2
    turn = np.argsort(np.abs(omega))[:2] if net.shapes.turns else ()
    return [(complex(w), float(a)) for i, (w, a) in enumerate(zip(omega, action)) if i not in turn and w.real > -1e-3]


FAST = 15.0


class Moving:
    """Changes on a round space that moves. Nothing is left out: all functions of ``net`` take part.

    The equations are p = M c' + G c and p' = back c' - S c. A step solves them at the three ``GAUSS`` points together.
    This method is of sixth order, and it keeps the product that the equations conserve, apart from the damping. The
    space at rest serves as a first guess for the solution, which is then improved until it stands still.

    The waves of the space at rest below ``reach``, each with unit action, are what a calculation starts with and what
    it is read off with. ``turn`` marks uniform turns of the field n, which are left out of these waves.

    Some of the fastest motions grow even at rest. They differ from grid to grid, so they belong to the grid and not to
    the space. These ``artifacts``, with frequencies above ``FAST``, lose a tenth of their amplitude in every step."""

    def __init__(self, net: Net, dt: float, damping: float = 3.0, reach: float = 5.2, tol: float = 1e-6):
        self.net, self.dt, self.damping, self.tol = net, dt, damping, tol
        shapes, n = net.shapes, net.shapes.size
        self.f, self.df = (x.astype(complex) for x in (net.f, net.df))
        self.back = [np.ascontiguousarray(x.transpose(0, 2, 1)) for x in (self.f, self.df)]
        # all small matrices, in the places of (c_t, c_x, c) on both sides. Only some of their entries are ever used
        place, parts = {"t": 0, "x": 1}, []
        for tables, hermitian in ((shapes.table, True), (shapes.damping, False)):
            for (a, b, _, _), part in tables.items():
                i, j = place.get(a, 2), place.get(b, 2)
                whole = np.zeros((3, n, 3, n), complex)
                if not hermitian or i <= j:                 # the others are the mirror images of these
                    whole[i, :, j] = part
                whole = whole.reshape(3 * n, 3 * n)
                parts.append((whole + whole.conj().T) / (2 if i == j else 1) if hermitian else whole)
        parts = np.array(parts).reshape(len(parts), -1)
        self.used = np.flatnonzero(np.abs(parts).max(0) > 1e-13)
        self.parts = np.ascontiguousarray(parts[:, self.used]).view(float)
        none = np.zeros((8, len(net.model.ell)))
        M, G, back, S = self.rest = net.matrices(numbers(net.model, getattr(net.model, "still", none), none, damping))
        values, self.mix = np.linalg.eig(STAGES)
        self.split, free = np.linalg.inv(self.mix), net.allowed
        self.guess = [free @ np.linalg.solve(M + dt * x * (G - back) + (dt * x) ** 2 * S, free.conj().T) for x in values]
        omega, X, look = _modes(self.rest, lambda w: (np.abs(w.real) < reach) & (w.imag > -1e-3)
                                | (np.abs(w.real) > FAST) & (w.imag > 1e-5))
        slow = np.abs(omega.real) < reach
        self.artifacts, self.omega, X, look = (X[:, ~slow], look[~slow]), omega[slow], X[:, slow], look[slow]
        self.turn = np.zeros(len(self.omega), bool)
        if shapes.turns:
            self.turn[np.argsort(np.abs(self.omega))[:2]] = True
        waves, action = ~self.turn, _action(X)
        size = np.where(waves, np.sqrt(np.abs(action)), 1)
        self.sign = np.where(waves, np.sign(action), 0).astype(int)
        self.modes, self.look = X / size, look * size[:, None]

    def local(self, y, v) -> np.ndarray:
        """The quadratic Lagrangian and the damping at every node, as matrices on (c_t, c_x, c)"""
        net, n = self.net, 3 * self.net.shapes.size
        weight = (net.strengths(numbers(net.model, y, v, self.damping)) * net.measure).T
        out = np.zeros((len(weight), n * n), complex)
        out[:, self.used] = (np.ascontiguousarray(weight) @ self.parts).view(complex)
        return out.reshape(-1, n, n)

    def apply(self, local, speed, c):
        """M c' + G c and back c' - S c, for coefficients (component, function, column) of all functions"""
        n = len(c)
        here = np.concatenate([self.f @ speed, self.df @ c, self.f @ c]).transpose(1, 0, 2)
        t, x, value = (local @ here).transpose(1, 0, 2).reshape(3, n, *here.shape[::2])
        return self.back[0] @ t, self.back[1] @ x + self.back[0] @ value

    def step(self, state, inside):
        """The next (c, p), from one and the backgrounds (y, v) at the ``GAUSS`` points of the step"""
        net, dt = self.net, self.dt
        shape = (net.shapes.size, net.count, state.shape[1])
        c, p = (net.allowed @ part for part in np.split(state, 2))
        local = [self.local(*s) for s in inside]
        speeds = np.zeros((len(WEIGHTS), *c.shape), complex)

        def slopes():
            places = c + dt * np.tensordot(STAGES, speeds, 1)
            return [np.array(x).reshape(speeds.shape) for x in zip(*(
                self.apply(m, a.reshape(shape), b.reshape(shape)) for m, a, b in zip(local, speeds, places)))]
        for self.rounds in range(1, 60):
            momentum, force = slopes()
            left = np.tensordot(self.split, p + dt * np.tensordot(STAGES, force, 1) - momentum, 1)
            change = np.tensordot(self.mix, np.array([a @ b for a, b in zip(self.guess, left)]), 1)
            speeds = speeds + change
            size = np.linalg.norm(change, axis=(0, 1)) / np.linalg.norm(speeds, axis=(0, 1))
            if size.max() < self.tol:
                break
        else:
            raise ArithmeticError("a step could not be solved")
        new = np.concatenate([net.allowed.conj().T @ x for x in (np.tensordot(WEIGHTS, y, 1) for y in (speeds, slopes()[1]))])
        state = state + dt * new
        modes, look = self.artifacts
        return state - 0.1 * modes @ (look @ state)


def product(one: np.ndarray, two: np.ndarray) -> np.ndarray:
    """The product of changes (c, p) that the equations conserve. For a wave of unit action with itself it is its sign"""
    n = len(one) // 2
    return 1j * (one[:n].conj().T @ two[n:] - one[n:].conj().T @ two[:n])
