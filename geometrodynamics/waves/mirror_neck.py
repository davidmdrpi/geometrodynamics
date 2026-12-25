"""A neck that is a mirror, held open by a brane and a radial flux. Radius, beams, waves and detector all move.

Protocol: docs/neck_support_prereg.md. Results: docs/neck_support.md.

The points s and -s of the loop are the same place, so no net energy can pass the neck and it cannot slide in its
support. The support follows from an action: Einstein gravity, a brane of negative tension on the mirror, and a
three-form with the flux q through every sphere. Everything is S^3-symmetric and written on the whole loop, as in
light_beams.py. Its two halves are copies of the one real half.

R is the area radius, N the lapse, F = |grad R|^2, and x the optical distance from the neck. ``slope`` is
dR/dx = N sqrt(F). Light and the conformal scalar see ``-dt^2 + dx^2 + (R / N)^2 dOmega_3^2``.

- The hole reaches from the neck (R = b) to the mouth (R = R_m). It holds the flux, the beams and Lambda = 3.
- The volume reaches from the mouth to the equator. Free dust is added there, so that N = 1. It does not move: that
  something holds it is an assumption.
- Two Maxwell fields. The one of the detector changes its sign at the mirror. Its flux Pi through the loop and its
  holonomy theta are the detector. The other does not change its sign. Its flux starts on the charges of the beams.
  With an odd scalar phi their energy density is ``((Pi^2 + Phi^2) cosh phi - 2 Pi Phi sinh phi) / (2 R^6)``.
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np
from numpy.polynomial import legendre as leg
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize_scalar

from geometrodynamics.waves.light_beams import KALUZA_KLEIN

LAMBDA = 3.0                     # the empty volume is half of a unit S^4 with its dust
XI = 3 / 16                      # conformal coupling in five dimensions
CELLS = (8, 5)                   # elements in the hole and in the volume
LOST = 0.3                       # a run ends when the neck's radius has changed by more than this part of b


def partial_sums(points: int) -> np.ndarray:
    """Matrix that turns values at the Gauss nodes of (-1, 1) into the integrals from -1 to each node."""
    x = leg.leggauss(points)[0]
    return leg.legval(x, leg.legint(np.eye(points), lbnd=-1, axis=0)).T @ np.linalg.inv(leg.legvander(x, points - 1))


def running(weights: np.ndarray, f: np.ndarray, points: int) -> Tuple[np.ndarray, float]:
    """``int f`` from the first element's edge to every node, and over everything."""
    each = (weights * f).reshape(-1, points)
    ends = np.cumsum(each.sum(axis=1))
    inside = each / leg.leggauss(points)[1] @ partial_sums(points).T
    return (np.r_[0, ends[:-1]][:, None] + inside).ravel(), float(ends[-1])


def still_neck(b: float, flux: float, light: float, *, gravity: float = KALUZA_KLEIN, cells=CELLS,
               order: int = 10) -> Dict:
    """The static neck with even beams.

    ``flux`` is q^2 / b^4 and ``light`` the energy of each beam per optical length over b^2. In the hole

        (R^2 (1 - F))' = 2 q^2 / R^3 + (2/3) Lambda R^3 + 2 gravity u / N^2,
        F N'/N = (1 - F) / R - q^2 / R^5 - Lambda R / 3 + gravity u / (R N)^2,

    with ' = d/dR. The brane of pure tension sits where N'/N = 1/R. At the mouth N = 1 and N' = 0, as in the volume.
    There ``F = 1 - Lambda R^2 / 3 - q^2 / R^4 + gravity u / R``.
    """
    points, u, q2 = order + 8, light * b * b, flux * b ** 4
    nodes, weights = leg.leggauss(points)

    def hole(below, mouth):
        edges = b * np.exp(np.linspace(0, 1, cells[0] + 1) ** 1.2 * math.log(mouth / b))
        half = np.diff(edges) / 2
        R, dR = ((edges[:-1] + half)[:, None] + half[:, None] * nodes).ravel(), (half[:, None] * weights).ravel()
        F = 1 - (below + q2 / b ** 2 - q2 / R ** 2 + LAMBDA / 6 * (R ** 4 - b ** 4)) / R ** 2
        log_slope = np.zeros_like(R)
        for _ in range(200):
            bend, total = running(dR, (2 * (1 - F) / R - 2 * q2 / R ** 5 - 2 / 3 * LAMBDA * R) / F, points)
            source = 2 * q2 / R ** 3 + 2 / 3 * LAMBDA * R ** 3 + 2 * gravity * u * F * np.exp(-2 * log_slope)
            mass, added = running(dR, source, points)
            at_mouth = 1 - (below + added) / mouth ** 2
            new_slope, new_F = bend - total + math.log(at_mouth) / 2, 1 - (below + mass) / R ** 2
            change = max(np.max(np.abs(new_slope - log_slope)), np.max(np.abs(new_F - F)))
            log_slope, F = new_slope, new_F
            if change < 1e-14:
                break
        at_neck, slope = 1 - below / b ** 2, math.exp(math.log(at_mouth) / 2 - total)
        # N'/N - 1/R at the neck and N'/N at the mouth, both to vanish
        light = gravity * u * at_neck / slope ** 2 / b
        miss = ((1 - at_neck - q2 / b ** 4 - LAMBDA * b * b / 3 + light) / at_neck - 1,
                (1 - at_mouth - q2 / mouth ** 4 - LAMBDA * mouth ** 2 / 3 + gravity * u / mouth) / at_mouth)
        return R, dR, F, np.exp(log_slope), slope, at_neck, at_mouth, np.array(miss)

    mass = (b ** 4 + 3 * q2) / (2 * b * b)
    guess = np.array([mass / b ** 2 - flux + LAMBDA * b * b / 6, (2 * mass) ** 0.25])
    for _ in range(60):
        miss, jacobian = hole(guess[0] * b * b, guess[1])[-1], np.zeros((2, 2))
        for k in (0, 1):
            moved = guess.copy()
            moved[k] += 1e-6
            jacobian[:, k] = (hole(moved[0] * b * b, moved[1])[-1] - miss) / 1e-6
        step = np.linalg.solve(jacobian, miss)
        guess = guess - step
        if np.max(np.abs(step)) < 1e-12:
            break
    mouth = float(guess[1])
    R, dR, F, slope, neck_slope, neck_F, mouth_F, _ = hole(guess[0] * b * b, mouth)

    def volume(R):
        return 1 - LAMBDA / 3 * R * R - q2 / R ** 4 + gravity * u / R
    equator = brentq(volume, 0.8, 1.3)
    edges = np.linspace(math.acos(mouth / equator), 0, cells[1] + 1)
    half = -np.diff(edges) / 2
    angle = ((edges[:-1] - half)[:, None] - half[:, None] * nodes).ravel()
    outer = equator * np.cos(angle)
    lapse_bend = (-q2 / R ** 5 - LAMBDA * R / 3 + gravity * u * F / slope ** 2 / R ** 2 + (1 - F) / R) / F
    N = np.r_[slope / np.sqrt(F), np.ones_like(outer)]
    slope, F = np.r_[slope, np.sqrt(volume(outer))], np.r_[F, volume(outer)]
    dx = np.r_[dR, equator * np.sin(angle) * np.repeat(half, points) * np.tile(weights, cells[1])] / slope
    R, lapse_bend = np.r_[R, outer], np.r_[lapse_bend, 0 * outer]
    x, L = running(dx, np.ones_like(dx), points)
    return dict(b=b, flux=flux, light=light, u=u, q2=q2, gravity=gravity, mouth=mouth, mouth_F=mouth_F, neck_F=neck_F,
                neck_slope=neck_slope, neck_lapse=neck_slope / math.sqrt(neck_F), equator=equator, R=R, N=N, F=F,
                slope=slope, dx=dx, x=x, L=L, radius=R / N, turn=slope / N * (1 - R * lapse_bend), points=points,
                order=order, cells=cells)


def odd_waves(neck: Dict, count: int = 20) -> Tuple[np.ndarray, np.ndarray]:
    """Frequencies and shapes of the odd S^3-symmetric waves. The conformal field has norm 1 over the whole loop."""
    order, points = neck["order"], neck["points"]
    nodes, weights = leg.leggauss(points)
    corners = np.cos(np.pi * np.arange(order, -1, -1) / order)
    inverse = np.linalg.inv(leg.legvander(corners, order))
    V = leg.legvander(nodes, order) @ inverse
    D = leg.legval(nodes, leg.legder(np.eye(order + 1), axis=0)).T @ inverse
    elements = len(neck["R"]) // points
    size = elements * order + 1
    K, M, shapes = np.zeros((size, size)), np.zeros((size, size)), np.zeros((elements * points, size))
    for i in range(elements):
        own, here = slice(i * points, (i + 1) * points), slice(i * order, (i + 1) * order + 1)
        dx, r, turn = neck["dx"][own], neck["radius"][own], neck["turn"][own]
        slope = D * (weights / dx)[:, None]
        cross, bent = 6 * XI * (V.T * (dx * r * r * turn)) @ slope, 6 * XI * (V.T * (dx * r * (1 + turn ** 2))) @ V
        K[here, here] += (slope.T * (dx * r ** 3)) @ slope + bent + cross + cross.T
        M[here, here] += (V.T * (dx * r ** 3)) @ V
        shapes[own, here] = V
    values, vectors = eigh(K[1:-1, 1:-1], M[1:-1, 1:-1])
    return np.sqrt(values[:count]), shapes[:, 1:-1] @ vectors[:, :count] / math.sqrt(2)


def lateness(b: float, flux: float, light: float, **options) -> float:
    """By how much a round trip of light takes longer than the two lowest odd waves need to refocus."""
    neck = still_neck(b, flux, light, **options)
    omega = odd_waves(neck, 2)[0]
    return 2 * neck["L"] - 2 * math.pi / (omega[1] - omega[0])


def radius_motion(neck: Dict) -> Tuple[float, float]:
    """``(Omega^2, Gamma)`` of ``y'' + Gamma y' + Omega^2 y = 0`` for a small change y of the neck's radius.

    The junction condition reads ``R'^2 + F = tension^2 R^2`` in the brane's proper time. Steady light falls on the
    brane. What the reflected light does to the hole on its way out is left out.
    """
    b, F, S, u, g = (neck[k] for k in ("b", "neck_F", "neck_slope", "u", "gravity"))
    fall = 1 / b + ((1 - F) / b - neck["q2"] / b ** 5 - LAMBDA * b / 3 - g * u * F / (S * b) ** 2) / F
    pull = 2 * F / b ** 2 + 1 / b ** 2 - 5 * neck["q2"] / b ** 6 + LAMBDA / 3 + 2 * g * u * F / (S * b) ** 2 * fall
    return -pull * neck["neck_lapse"] ** 2, 2 * g * u / (b * b * S)


def plan(flux: float, light: float, ratio: float = 6.0, *, b: float = None, layer: float = 0.95, waves: int = 20,
         tuned: bool = True, **options) -> Dict:
    """A neck, its beams, and the detector and packet that go with them.

    Without ``b`` the neck gets the radius at which light and the two lowest odd waves come back together. ``ratio``
    is the energy per charge at the crest of a beam. ``layer`` is the part of the hole, in x, that moves along when
    the neck's radius changes. It is a choice of coordinates.
    """
    if b is None:
        b = brentq(lateness, 0.05, 0.14, args=(flux, light), xtol=1e-12)
    neck = still_neck(b, flux, light, **options)
    omega, shapes = odd_waves(neck, waves)
    points, inside, u = neck["points"], neck["cells"][0] * neck["points"], neck["u"]

    def with_mouth(f, value=0.0):                   # an extra node at the mouth, without weight
        return np.insert(f, inside, value, axis=0)
    dx, R, N = neck["dx"], neck["R"], neck["N"]
    depth = float(dx[:inside].sum())
    p = {k: neck[k] for k in ("b", "flux", "light", "u", "q2", "gravity", "mouth", "mouth_F", "neck_F", "neck_slope",
                              "neck_lapse", "equator", "L", "points")}
    p.update(ratio=ratio, period=2 * neck["L"], crest=u / ratio, omega=omega, inside=inside, depth=depth,
             x=with_mouth(neck["x"], depth), w=with_mouth(dx), field=with_mouth(dx * N * N / R ** 3),
             phi=with_mouth(shapes / N[:, None] ** 1.5))
    p["loop"] = 2 * float(p["field"].sum())
    S, F, r = neck["slope"][:inside], neck["F"][:inside], R[:inside]
    p.update(partial=partial_sums(points) / leg.leggauss(points)[1], R=r, S=S,
             S1=S * S * (2 * (1 - F) / r - 2 * p["q2"] / r ** 5 - 2 / 3 * LAMBDA * r) / F)
    z = p["x"][:inside] / (layer * depth)
    hump = np.where(z < 1, 1 - z * z, 0.0)
    p.update(D=hump ** 4, D1=-8 * z * hump ** 3 / (layer * depth),
             D2=(-8 * hump ** 3 + 48 * z * z * hump ** 2) / (layer * depth) ** 2)
    p["tension2"] = p["neck_F"] / b ** 2
    p["radius_motion"] = radius_motion(neck)
    # charge at rest in the volume that cancels the beams' charge: evenly spread, as is the dust's proper volume
    ball, total = running(dx, np.where(np.arange(len(dx)) < inside, 0.0, R ** 3), points)
    p["still"] = with_mouth(-p["crest"] * neck["L"] * ball / total)
    reads = reading(p)
    p["angle"] = float(np.linalg.norm(reads))
    p["v"], p["contacts"] = reads / p["angle"], math.pi / 2 / p["angle"]
    if tuned:
        p["frequency"] = tune(p)
    return p


def gravity_inside(p: Dict, E: np.ndarray, at_mouth: float, y: float, push: float, field: np.ndarray):
    """Energy of the brane and of all that is inside the mouth, for one half, and its derivatives.

    Slices of constant time are chosen so that the spheres' mean curvature in time vanishes. Then the constraints of
    Einstein's equations can be solved exactly. E(x) is the energy of the light between the neck and x, ``field`` the
    numerator of the Maxwell fields' energy density, y = R_b - b, and ``push`` the momentum of the brane. With
    ``G(x) = gravity int_x dE / (R_x R^2)`` up to the mouth and ``eta = gravity push / (2 R_b^2)``

        H = -(2 / gravity) R_m sqrt(Y),
        Y = tension^2 R_b^4 exp(-G(0)) / cosh(eta)^2 + int c exp(-G) R_x dx,
        c = 2 R - (2 q^2 + gravity field / 2) / R^3 - (2/3) Lambda R^3.

    Y is ``R^2 F`` at the mouth. This is the energy of a hole whose rim has the fixed radius R_m and lapse 1. The first
    term is the junction condition of the brane, which moves with the rapidity eta. Returns H and its derivatives by
    E, at_mouth, y, push and field.
    """
    g, q2, mouth, points, inside = p["gravity"], p["q2"], p["mouth"], p["points"], p["inside"]
    w, A = p["w"][:inside], p["partial"]
    R, S, S1 = p["R"] + y * p["D"], p["S"] + y * p["D1"], p["S1"] + y * p["D2"]
    k = 1 / (S * R * R)
    fade = S1 / S + 2 * S / R
    k1 = -k * fade
    k_y = -k * (p["D1"] / S + 2 * p["D"] / R)
    k1_y = -k_y * fade - k * (p["D2"] / S - S1 * p["D1"] / S ** 2 + 2 * p["D1"] / R - 2 * S * p["D"] / R ** 2)
    k_mouth = 1 / (math.sqrt(p["mouth_F"]) * mouth ** 2)
    source = 2 * q2 + g / 2 * field
    c = 2 * R - source / R ** 3 - 2 / 3 * LAMBDA * R ** 3

    def below(each):                                # sums from the neck to every node, from weighted values
        each = each.reshape(-1, points)
        ends = np.cumsum(each.sum(axis=1))
        return (np.r_[0, ends[:-1]][:, None] + each @ A.T).ravel(), float(ends[-1])
    part, total = below(w * E * k1)
    G = g * (at_mouth * k_mouth - E * k - (total - part))
    G0, fall = g * (at_mouth * k_mouth - total), np.exp(-G)
    R_b = p["b"] + y
    eta = g * push / (2 * R_b * R_b)
    brane = p["tension2"] * R_b ** 4 * math.exp(-G0) / math.cosh(eta) ** 2
    share = w * c * S * fall
    Y = brane + float(share.sum())
    H, scale = -2 / g * mouth * math.sqrt(Y), -mouth / (g * math.sqrt(Y))
    each = share.reshape(-1, points)
    ends = each.sum(axis=1)
    above = w * ((ends.sum() - np.cumsum(ends))[:, None] + each @ A).ravel()
    by_E = scale * g * (share * k + Y * w * k1 - above * k1)
    by_y = scale * (brane * 4 * (1 + eta * math.tanh(eta)) / R_b
                    + np.sum(w * fall * ((2 + 3 * source / R ** 4 - 2 * LAMBDA * R * R) * p["D"] * S + c * p["D1"]))
                    + g * (np.sum(share * E * k_y) + np.sum((Y * w - above) * E * k1_y)))
    by_push = -scale * brane * math.tanh(eta) * g / R_b ** 2
    return H, by_E, -scale * g * Y * k_mouth, float(by_y), by_push, -scale * g / 2 * w * S * fall / R ** 3


def profile(p: Dict, shells: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Lead over the crest, charge and energy of the shells. The energy is the same everywhere."""
    lead = ((np.arange(shells) + 0.5) / shells * 2 - 1) * p["L"]
    each = 2 * p["L"] / shells
    return lead, p["crest"] * (1 + np.cos(math.pi * lead / p["L"])) / 2 * each, np.full(shells, p["u"] * each)


def reading(p: Dict, frequency: float = 2.5, count: int = 6) -> np.ndarray:
    """What the detector takes from each odd wave in one round trip of even beams, to first order."""
    beat = p["omega"][:count] - frequency
    drive = math.sqrt(frequency / p["loop"]) * p["phi"][:, :count] / np.sqrt(p["omega"][:count]) * p["field"][:, None]
    lead, charge, _ = profile(p, 400)
    window = 2 * p["x"][:, None] * np.sinc(beat * p["x"][:, None] / math.pi)
    moving = np.sum(drive * window, axis=0) * (np.exp(1j * np.outer(beat, lead)) @ charge)
    return (moving + (p["still"] @ drive) * 2 * p["L"] * np.sinc(beat * p["L"] / math.pi)).real


class RadiusLost(Exception):
    """The neck has moved by more than ``LOST`` b. This is a result of the motion, not a numerical error.

    ``change`` is y / b after the first step beyond the limit, and ``time`` the time of that step.
    """

    def __init__(self, change: float, time: float):
        super().__init__(change, time)
        self.change, self.time = change, time

    def __str__(self):
        return f"the neck's radius has changed by {self.change:+.3f} b at the time {self.time:.2f}"


class MirrorNeck:
    """Shells of charged light, the radius of the neck, odd waves, and the detector, in Hamiltonian form.

    A shell comes in at -L < X < 0, turns at the neck and goes out at 0 < X < L. The equator is the other mirror.
    ``energy`` holds the shells' energies in one half. Where the radius changes, the coordinates move along in the
    hole: ``R(x) + y D(x)``. Light in that layer therefore adds to the momentum that belongs to y, and the brane's
    own momentum is ``push - sum(+-energy D / R_x)`` with + for outgoing light.

    ``weigh=False`` leaves out the weight of the Maxwell fields, ``rigid=True`` holds the radius, ``charged=False``
    takes the charges away. ``delay`` is by how much the packet comes too late.

    The detector's restoring force is put in by hand, and its energy has no weight. So the energy of the hole swings
    although none flows through the mouth, which Einstein's equations forbid. ``heavy_spring=True`` gives this energy
    weight and spreads it like that of the field. The registered runs of docs/neck_support.md did not have this.
    """

    def __init__(self, p: Dict, action: float = 0.0, phase: float = 0.0, *, delay: float = 0.0, kick: float = 0.0,
                 dt: float = 0.03, shells: int = 64, width: float = 0.16, modes: int = 12, weigh: bool = True,
                 rigid: bool = False, charged: bool = True, heavy_spring: bool = False):
        self.p, self.L, self.width, self.weigh, self.rigid, self.action = p, p["L"], width, weigh, rigid, action
        self.heavy_spring = heavy_spring
        self.steps = math.ceil(p["period"] / dt)
        self.h, self.w = p["period"] / self.steps, p.get("frequency", 2.5)
        self.spring = self.w ** 2 / p["loop"]
        self.omega, self.phi = p["omega"][:modes], p["phi"][:, :modes]
        self.q, self.k, self.flux, self.theta = np.zeros(modes), np.zeros(modes), 0.0, 0.0
        if action:
            z = math.sqrt(action) * p["v"] * np.exp(1j * (phase + self.omega[:len(p["v"])] * (p["period"] / 2 + delay)))
            root = np.sqrt(self.omega[:len(z)])
            self.q[:len(z)], self.k[:len(z)] = math.sqrt(2) * z.real / root, math.sqrt(2) * z.imag * root
        lead, charge, energy = profile(p, shells)
        self.X, self.energy, self.start = lead - self.L, energy, energy[0]
        self.charge, self.still = (charge, p["still"]) if charged else (0 * charge, 0 * p["still"])
        self.half, self.inside = len(p["x"]), p["inside"]
        self.nodes = np.concatenate([np.r_[-p["x"][::-1], p["x"]] + 2 * self.L * m for m in (-1, 0, 1)])
        angle = self.omega * self.h / 2
        self.turn = np.cos(angle), np.sin(angle) / self.omega, np.sin(angle) * self.omega
        near = self.near(self.X)
        E = self.within(self.energy, near)
        self.even = E
        self.rest = gravity_inside(p, E[:self.inside], E[self.inside], 0.0, 0.0, 0 * p["R"])
        self.y, self.time = kick * p["b"], 0.0
        self.push = float(self.energy @ self.moving_layer(near, self.y)[0])

    def near(self, X):
        """Which nodes lie inside each shell, which part of the shell lies below them, and its density there."""
        place = X - 2 * self.L * np.floor(X / (2 * self.L) + 0.5)
        first = np.searchsorted(self.nodes, place - self.width)
        end = np.searchsorted(self.nodes, place + self.width)
        count = end - first
        shell = np.repeat(np.arange(len(X)), count)
        node = np.arange(len(shell)) + np.repeat(end - np.cumsum(count), count)
        z = (self.nodes[node] - place[shell]) / self.width
        return shell, node, z, 0.5 + z * (15 - z * z * (10 - 3 * z * z)) / 16, end

    def within(self, amount, near):
        """Sum of ``amount`` over the shells between the neck and each node, on both ways."""
        shell, node, _, below, end = near
        size = len(self.nodes)
        f = np.bincount(node, amount[shell] * below, size) + np.cumsum(np.bincount(end, amount, size + 1))[:size]
        f = f.reshape(3, -1).sum(axis=0)
        return f[self.half:] - f[:self.half][::-1]

    def spread(self, rate):
        return np.tile(np.r_[-rate[::-1], rate], 3)

    def by_amount(self, rate, near):
        """Derivative of ``rate @ within(amount)`` by each amount."""
        shell, node, _, below, end = near
        rate = self.spread(rate)
        beyond = np.r_[np.cumsum(rate[::-1])[::-1], 0]
        return beyond[end] + np.bincount(shell, rate[node] * below, len(end))

    def by_place(self, rate, near):
        """Minus the derivative of the same by each X, over the amount."""
        shell, node, z, _, end = near
        return np.bincount(shell, self.spread(rate)[node] * (1 - z * z) ** 2, len(end)) * 15 / 16 / self.width

    def moving_layer(self, near, y):
        """``+-D / R_x`` at each shell, and its derivatives by X and by y."""
        shell, node, z, _, end = near
        p, w, S = self.p, self.p["w"][:self.inside], self.p["S"] + y * self.p["D1"]
        rate, change = np.zeros(self.half), np.zeros(self.half)
        rate[:self.inside], change[:self.inside] = w * p["D"] / S, -w * p["D"] * p["D1"] / S ** 2
        slope = np.bincount(shell, self.spread(rate)[node] * z * (1 - z * z), len(end)) * 15 / 4 / self.width ** 2
        return self.by_place(rate, near), slope, self.by_place(change, near)

    def weighed(self, field):
        """The part of the energy density in the hole that has weight"""
        spring = (self.w * self.theta / self.p["loop"]) ** 2 if self.heavy_spring else 0.0
        return (field[:self.inside] + spring) * self.weigh

    def rates(self, X, energy, y, push):
        """Everything but free motion: the rates of X, energy, y, push, theta, the waves' momenta, and the flux."""
        p, n, near = self.p, self.inside, self.near(X)
        lean, lean_X, lean_y = self.moving_layer(near, y)
        Phi, E = self.within(self.charge, near) + self.still, self.within(energy, near)
        cosh, sinh, Pi = self.cosh, self.sinh, self.flux
        field = (Pi * Pi + Phi * Phi) * cosh - 2 * Pi * Phi * sinh
        _, by_E, by_mouth, by_y, by_push, by_field = gravity_inside(
            p, E[:n], E[n], y, push - energy @ lean, self.weighed(field))
        rate, weight = np.zeros(self.half), p["field"] / 2
        rate[:n], rate[n] = by_E - self.rest[1], by_mouth - self.rest[2]
        if self.weigh:
            weight = np.r_[by_field, weight[n:]]
        dX = self.by_amount(rate, near) - by_push * lean
        dE = energy * (self.by_place(rate, near) + by_push * lean_X)
        dE = dE + self.charge * self.by_place(weight * 2 * (Phi * cosh - Pi * sinh), near)
        d_push = -(by_y - self.rest[3] - by_push * (energy @ lean_y))
        d_theta = 4 * np.sum(weight * (Pi * cosh - Phi * sinh)) - p["loop"] * Pi
        d_waves = -2 * (self.phi.T @ (weight * ((Pi * Pi + Phi * Phi) * sinh - 2 * Pi * Phi * cosh)))
        d_flux = self.spring * self.theta * (1 - 4 * np.sum(weight) / p["loop"]) if self.heavy_spring else 0.0
        return (dX, dE, *((0.0, 0.0) if self.rigid else (by_push, d_push)), d_theta, d_waves, d_flux)

    def drift(self):
        """Free light, waves and detector for half a step."""
        cos, over, times = self.turn
        self.q, self.k = cos * self.q + over * self.k, cos * self.k - times * self.q
        c, s, ratio = math.cos(self.w * self.h / 2), math.sin(self.w * self.h / 2), self.p["loop"] / self.w
        self.flux, self.theta = c * self.flux - s / ratio * self.theta, c * self.theta + s * ratio * self.flux
        self.X = self.X + self.h / 2

    def step(self):
        """One time step. A value that is not finite raises FloatingPointError."""
        self.drift()
        phi = self.phi @ self.q
        self.cosh, self.sinh, h = np.cosh(phi), np.sinh(phi), self.h
        state, theta, flux = (self.X, self.energy, self.y, self.push), self.theta, self.flux
        rate = self.rates(*state)
        middle = [a + h / 2 * r for a, r in zip(state, rate)]
        if self.heavy_spring:
            self.theta, self.flux = theta + h / 2 * rate[4], flux + h / 2 * rate[6]
        rate = self.rates(*middle)
        self.X, self.energy, self.y, self.push = [a + h * r for a, r in zip(state, rate)]
        self.theta, self.k, self.flux = theta + h * rate[4], self.k + h * rate[5], flux + h * rate[6]
        self.drift()
        self.time += h
        if not math.isfinite(self.y + self.push + self.flux + self.theta
                             + float(self.X.sum() + self.energy.sum() + self.q.sum() + self.k.sum())):
            raise FloatingPointError(f"a value is not finite at the time {self.time:.2f}")

    def round_trip(self) -> float:
        """One round trip. Returns the largest change of the radius on the way, over b.

        Raises ``RadiusLost`` if that exceeds ``LOST``. Numerical errors are not caught here.
        """
        most = 0.0
        for _ in range(self.steps):
            self.step()
            most = max(most, abs(self.y))
            if most > LOST * self.p["b"]:
                raise RadiusLost(float(self.y / self.p["b"]), self.time)
        return float(most / self.p["b"])

    def detector_action(self) -> float:
        return (self.p["loop"] * self.flux ** 2 + self.spring * self.theta ** 2) / 2 / self.w

    def wave_action(self) -> float:
        return float(np.sum(self.k ** 2 / self.omega + self.omega * self.q ** 2)) / 2

    def unevenness(self) -> float:
        """Largest departure of a shell's energy from the common start value, over that value."""
        return float(np.max(np.abs(self.energy / self.start - 1)))

    def energies(self) -> Dict[str, float]:
        """On the whole loop. ``gravity`` is what the hole's energy changes beyond the light's own."""
        p, n, near = self.p, self.inside, self.near(self.X)
        Phi, E = self.within(self.charge, near) + self.still, self.within(self.energy, near)
        phi = self.phi @ self.q
        field = (self.flux ** 2 + Phi ** 2) * np.cosh(phi) - 2 * self.flux * Phi * np.sinh(phi)
        weighed = self.weighed(field)
        push = self.push - self.energy @ self.moving_layer(near, self.y)[0]
        H = gravity_inside(p, E[:n], E[n], self.y, push, weighed)[0]
        change = E - self.even
        linear = self.rest[1] @ change[:n] + self.rest[2] * change[n] + self.rest[3] * self.y
        out = dict(waves=float(np.sum(self.k ** 2 + (self.omega * self.q) ** 2)) / 2,
                   spring=self.spring * self.theta ** 2 / 2, fields=float(p["field"] @ field),
                   light=2 * float(self.energy.sum()),
                   gravity=2 * (H - self.rest[0] - linear) - float(p["field"][:n] @ weighed))
        return dict(out, total=sum(out.values()))


def one_trip(p: Dict, frequency: float, *, modes: int = 12, shells: int = 64, dt: float = 0.03) -> np.ndarray:
    """Matrix that one round trip of even beams applies to weak waves and the detector.

    Coordinates ``(sqrt(w) q, k / sqrt(w))`` for every wave and then the detector, so that half the square of a vector
    is its action. The neck and the beams stay as they are.
    """
    s = MirrorNeck(dict(p, frequency=frequency), shells=shells, dt=dt, modes=modes)
    field, ratio, X, M = p["field"], p["loop"] / frequency, s.X, np.eye(2 * modes + 2)
    waves, momenta, flux, theta = slice(0, modes), slice(modes, 2 * modes), 2 * modes, 2 * modes + 1
    cos, over, times = (t[:, None] for t in s.turn)
    c, d = math.cos(frequency * s.h / 2), math.sin(frequency * s.h / 2)

    def drift():
        q, k = M[waves].copy(), M[momenta].copy()
        M[waves], M[momenta] = cos * q + over * k, cos * k - times * q
        Pi, holonomy = M[flux].copy(), M[theta].copy()
        M[flux], M[theta] = c * Pi - d / ratio * holonomy, c * holonomy + d * ratio * Pi
    for _ in range(s.steps):
        drift()
        X = X + s.h / 2
        Phi = s.within(s.charge, s.near(X)) + s.still
        reads, softens = s.phi.T @ (field * Phi), (s.phi.T * (field * Phi ** 2)) @ s.phi
        M[momenta] += s.h * (2 * np.outer(reads, M[flux]) - softens @ M[waves])
        M[theta] -= 2 * s.h * (reads @ M[waves])
        drift()
        X = X + s.h / 2
    root = np.sqrt(s.omega)
    unit = np.r_[root, 1 / root, math.sqrt(ratio), 1 / math.sqrt(ratio)]
    return unit[:, None] * M / unit


def calculated_shares(p: Dict, trips: int, phase: float = 0.0, *, frequency: float = None, delay: float = 0.0,
                      modes: int = 12, **options) -> np.ndarray:
    """Share of a weak packet's action in the detector after each round trip, for beams and a neck that never change."""
    M = one_trip(p, frequency or p["frequency"], modes=modes, **options)
    n = len(p["v"])
    z = p["v"] * np.exp(1j * (phase + p["omega"][:n] * (p["period"] / 2 + delay)))
    state = np.zeros(2 * modes + 2)
    state[:n], state[modes:modes + n] = math.sqrt(2) * z.real, math.sqrt(2) * z.imag
    shares = []
    for _ in range(trips):
        state = M @ state
        shares.append(float(state[-2] ** 2 + state[-1] ** 2) / 2)
    return np.array(shares)


def tune(p: Dict) -> float:
    """The detector's frequency at which a weak packet is taken most completely, if beams and neck never change."""
    trips = int(1.5 * p["contacts"])

    def missed(w):
        return 1 - float(np.max(calculated_shares(p, trips, frequency=w)))
    tries = 2.5 + np.linspace(-0.012, 0.02, 9)
    best = int(np.argmin([missed(w) for w in tries]))
    return float(minimize_scalar(missed, bounds=(tries[max(best - 1, 0)], tries[min(best + 1, 8)]), method="bounded",
                                 options=dict(xatol=1e-6)).x)
