"""Two light-like beams that fill the handle and keep time with the waves by their own weight.

``charge_clock`` lets two clouds of charge work the flux detector, but at the Kaluza-Klein coupling
those clouds are far too heavy for the neck. Here each cloud is spread over the whole loop. It is a
beam with an even energy density ``energy`` and the charge density ``crest (1 + cos(pi x / L)) / 2``.

Such beams read only the two lowest odd waves, and two waves always refocus completely, after their
beat period ``2 pi / (omega_1 - omega_0)``. Light needs less time for a round trip, by ``gap``, about
``a^3``. The beams' gravity slows everything that passes the neck. The beams all pass it, but the waves
are spread over the volume and are delayed less. ``plan`` chooses the energy that closes the gap.

Units are those of ``charge_clock``. An energy E has the gravitational radius ``r^2 = gravity E``. What
holds the handle open is unknown. We assume that this support

1. keeps every sphere at its place and at its radius ``rho(s)``;
2. changes its own energy only by the work of stretching along s;
3. answers a stretch by the factor ``exp(l)`` with the extra pressure ``(e + p) l exp(-2 l)`` along s,
   where e and p are its energy density and pressure without the beams. At the centre of the neck and
   at the equator Einstein's equations leave no other choice;
4. has a thin layer at each mouth. ``e + p`` changes its sign there, so the extra pressure along s jumps.
   The layer takes up the jump by the pressure ``2 tan(a) l exp(-l) / (8 pi G_5)`` along the sphere. It has
   no energy. The sphere keeps its radius, so the layer does no work. When the neck slides, the layer
   stays on its sphere and its pressure follows the stretch.

Elsewhere the pressure along the spheres follows from the conservation law. ``layer=False`` is another
support for comparison. Its extra pressure fades to nothing at the mouth, so it needs no layer.

A closed space has no total energy, so the volume gives what the beams hold, evenly and as light-like
matter. ``load`` solves Einstein's equations for even beams. During a run the beams become uneven. That
part acts to first order. With E(s) the energy between the neck and s, less that of even beams, its
gravitational energy is ``-gravity loop int E^2 / rho^3 ds``. This is the electric energy with the
opposite sign, so two shells with ``q q' = 2 gravity P P'`` do not push each other. Left out is the
effect of the uneven part on the strength of the contacts, which is below one per cent.

``LightBeams`` also leaves out the gravity of what one beam holds more than the other. ``SlidingNeck``
adds it. Then net energy passes the neck, which a neck at rest does not allow: it slides in its support.
"""

from __future__ import annotations

import copy
import math
from typing import Dict, Tuple

import numpy as np
from scipy.linalg import eigh, lstsq
from scipy.optimize import brentq, newton

from .antipodal_complex_structure import _segments, handle_geometry
from .charge_clock import SOFTENING, ClosedSystem, neutral_flux

KALUZA_KLEIN = 1 / 8        # gravitational radius squared over energy at g^2 = (8/3) 16 pi G
XI = 3 / 16                 # conformal coupling in five dimensions


def handle(a: float, *, order: int = 12, refine: int = 1, layer: bool = True) -> Dict:
    """Nodes on the half circle ``s >= 0``, with the shape functions ``V`` and their slopes ``D`` there.

    ``w`` are weights for ds over the half circle, ``turn`` and ``bend`` are rho' and rho''. ``grip`` is the
    support's extra pressure over ``(e + p) l exp(-2 l)``. It is 1 everywhere, or falls to 0 at the mouth if
    there is no ``layer``. ``lag`` is the factor by which this changes the delay behind an uneven load.
    """
    b, S = handle_geometry(a)
    points = order + 8
    x, weight = np.polynomial.legendre.leggauss(points)
    corners = np.cos(math.pi * np.arange(order, -1, -1) / order)
    inverse = np.linalg.inv(np.polynomial.legendre.legvander(corners, order))
    value = np.polynomial.legendre.legvander(x, order) @ inverse
    slope = np.polynomial.legendre.legval(
        x, np.polynomial.legendre.legder(np.eye(order + 1), axis=0)).T @ inverse
    elements = [(left, right, index, measure, radius)
                for index, (edges, measure, radius, _) in enumerate(_segments(a, False, 12.0, refine))
                for left, right in zip(edges[:-1], edges[1:])]
    size = len(elements) * points
    V, D = np.zeros((2, size, len(elements) * order + 1))
    s, w, rho = np.zeros((3, size))
    for n, (left, right, index, measure, radius) in enumerate(elements):
        rows, columns = slice(n * points, (n + 1) * points), slice(n * order, (n + 1) * order + 1)
        y = left + (right - left) / 2 * (x + 1)
        ds = (right - left) / 2 * measure(y)
        s[rows] = b * np.sinh(y) if index == 0 else S + y - a
        w[rows], rho[rows], V[rows, columns], D[rows, columns] = weight * ds, radius(y), value, slope / ds[:, None]
    neck = s < S
    turn, bend = np.where(neck, s / rho, np.cos(a + s - S)), np.where(neck, b * b / rho ** 3, -rho)
    fading = np.where(neck, (1 - rho ** 4 / b ** 2) / (1 - b * b), 1 - (turn / math.cos(a)) ** 2)
    grip = np.ones_like(s) if layer else fading
    antiderivatives = np.polynomial.legendre.legint(np.eye(points), lbnd=-1, axis=0)
    partial = np.polynomial.legendre.legval(x, antiderivatives).T @ np.linalg.inv(
        np.polynomial.legendre.legvander(x, points - 1)) / weight
    return dict(a=a, b=b, L=S + math.pi / 2 - a, s=s, w=w, rho=rho, V=V, D=D, neck=neck, partial=partial,
                turn=turn, bend=bend, grip=grip, lag=1 + (1 - grip) * rho * bend / (2 * turn) ** 2)


def integral(h: Dict, f: np.ndarray) -> np.ndarray:
    """``int f ds`` from the neck to every node, exact for a polynomial on each element."""
    points = len(h["partial"])
    pieces = (h["w"].reshape((-1,) + (1,) * (f.ndim - 1)) * f).reshape(-1, points, *f.shape[1:])
    ends = np.cumsum(pieces.sum(axis=1), axis=0)
    starts = np.concatenate([0 * ends[:1], ends[:-1]])
    return (starts[:, None] + np.einsum("mn,en...->em...", h["partial"], pieces)).reshape(f.shape)


def at_mouth(h: Dict, f: np.ndarray) -> Tuple[float, float]:
    """``f`` just inside and just outside the mouth, each from the polynomial on its own element."""
    points, end = len(h["partial"]), np.count_nonzero(h["neck"])
    x = np.polynomial.legendre.leggauss(points)[0]
    fits = np.polynomial.legendre.legfit(x, f[end - points:end + points].reshape(2, -1).T, points - 1)
    return float(fits[:, 0].sum()), float((-1.0) ** np.arange(points) @ fits[:, 1])


def load(h: Dict, energy: float, gravity: float = KALUZA_KLEIN) -> Tuple[np.ndarray, ...]:
    """``(A, N, dN / ds)`` for ``-N^2 dt^2 + A^2 ds^2 + rho^2 dOmega`` with two even, static beams.

    ``energy`` is that of each beam per optical length. With ``l = ln A``, ``y = (1 - exp(-2 l)) / 2``
    and ``beams = rho^3 k e / 3`` for their energy density e, the tt equation reads

        (rho^2 rho' y)' = beams - given rho^3 + rho^2 rho'' (work - y).

    ``work`` is what stretching puts into the support, in units of ``3 rho'' / (k rho)``. ``given`` makes
    the total vanish. The ss equation then yields N, with ``N = A`` at the equator as the unit of time.
    dN / ds jumps at the mouth if the support has a layer there.
    """
    w, rho, turn, bend, grip = (h[key] for key in ("w", "rho", "turn", "bend", "grip"))
    log_A = log_N = np.zeros_like(rho)
    for _ in range(200):
        pull_back = grip * log_A * np.exp(-2 * log_A)
        work = 1 - np.exp(-log_A) + grip * (np.exp(-log_A) - np.exp(-2 * log_A)) - pull_back
        beams = gravity * energy * np.exp(-2 * log_N)
        source = beams + rho ** 2 * bend * (work - (1 - np.exp(-2 * log_A)) / 2)
        given = np.sum(w * source) / np.sum(w * rho ** 3)
        y = integral(h, source - given * rho ** 3) / (rho ** 2 * turn)
        new_A = -np.log1p(-2 * y) / 2
        slope = np.exp(2 * new_A) * ((beams / rho ** 2 - given * rho - bend * grip * new_A * np.exp(-2 * new_A)) / turn
                                     + 2 * turn * y / rho)
        new_N = integral(h, slope)
        new_N += new_A[-1] - new_N[-1]
        change = max(np.max(np.abs(new_A - log_A)), np.max(np.abs(new_N - log_N)))
        log_A, log_N = new_A, new_N
        if change < 1e-13:
            break
    return np.exp(log_A), np.exp(log_N), slope * np.exp(log_N)


def waves(h: Dict, parity: int, energy: float = 0.0, gravity: float = KALUZA_KLEIN) -> Dict[str, np.ndarray]:
    """All k = 0 waves of the mesh, odd (-1) or even (+1), on the handle that carries the even beams.

    Light and the conformal scalar see only the optical length ``dx = A ds / N`` and the optical radius
    ``rho / N``. ``x`` is the optical distance from the neck and ``dx`` its weights. ``phi`` is the scalar
    itself, normalised so that the conformal field ``N^(3/2) phi`` has norm 1 over the whole circle.
    """
    A, N, slope = load(h, energy, gravity)
    keep = slice(1, -1) if parity < 0 else slice(0, None)
    dx, radius = h["w"] * A / N, h["rho"] / N
    turn = (h["turn"] - radius * slope) / A                     # d radius / dx
    V, D = h["V"][:, keep], h["D"][:, keep] * (N / A)[:, None]
    # xi R phi^2 in the weak form, with the second derivative of the radius integrated by parts. So the
    # curvature of the layer at the mouth is included.
    cross = 6 * XI * (V.T * (dx * radius ** 2 * turn)) @ D
    K = (D.T * (dx * radius ** 3)) @ D + 6 * XI * (V.T * (dx * radius * (1 + turn ** 2))) @ V + cross + cross.T
    values, vectors = eigh((V.T * (dx * radius ** 3)) @ V, K)
    up = np.argsort(-values)
    values, vectors = values[up], vectors[:, up]
    vectors = vectors / np.sqrt(2 * values)
    return dict(omega=1 / np.sqrt(values), phi=(V @ vectors) / N[:, None] ** 1.5, slope=D @ vectors,
                x=integral(h, A / N), dx=dx, radius=radius, clock=N, stretch=A)


def pull(h: Dict, modes: Dict, gravity: float = KALUZA_KLEIN) -> Tuple[np.ndarray, np.ndarray]:
    """``(X, P)``: energy ``sum_n E_n (X_nij x_i x_j + P_nij p_i p_j)`` of the odd waves in the field of E(s).

    To first order a load E gives ``A = 1 + alpha`` and ``N = 1 + alpha - psi`` with
    ``alpha = gravity E / (2 rho^2 rho')`` and ``psi = 2 gravity int_s^L E lag / rho^3 ds``. The energy is
    ``loop int ((alpha - psi) * energy density - alpha * pressure)`` with the conformal stress tensor of
    the waves. E_n is E at node n of the half circle, and both halves are counted.
    """
    s, w, rho, turn = (h[key] for key in ("s", "w", "rho", "turn"))
    f, d = modes["phi"], modes["slope"]
    tt = np.where(h["neck"], 0.0, 6.0)                          # Einstein tensor of the bare handle
    ss = np.where(h["neck"], -3 * h["b"] ** 2 / rho ** 4, -3.0)
    curvature = np.where(h["neck"], 0.0, 12.0)
    ff, dd, fd = f[:, :, None] * f[:, None], d[:, :, None] * d[:, None], f[:, :, None] * d[:, None]
    fd = fd + fd.transpose(0, 2, 1)

    def times(v, matrix):
        return v[:, None, None] * matrix
    inside_x = integral(h, times(rho ** 3 / 2, dd) + times(XI * tt * rho ** 3, ff)) - times(XI * rho ** 3, fd)
    inside_p = integral(h, times(rho ** 3 / 2, ff))
    rest_x = XI * (times(tt - ss - 2 * XI * curvature, ff) - 2 * dd - times(3 * turn / rho, fd))
    return tuple(times(2 * gravity * w, times(rho / (2 * turn), rest) - times(2 / rho ** 3 * h["lag"], inside))
                 for inside, rest in ((inside_x, rest_x), (inside_p, 2 * XI * ff)))


def window(beat, x):
    """``int cos(beat t) dt`` over ``|t| < x``."""
    return 2 * x * np.sinc(beat * x / math.pi)


def plan(a: float, *, ratio: float = 6.0, scale: float = 1.0, mass: float = 0.0, gravity: float = KALUZA_KLEIN,
         weightless: bool = False, layer: bool = True, count: int = 6, refine: int = 1) -> Dict:
    """What the handle and the beams fix before a run. Nothing is searched and nothing is simulated.

    ``ratio`` is the energy per charge at the crest. The beams' energy is the one that closes the gap.
    ``scale`` multiplies it after everything else is fixed, so it stands for an error in the energy.
    ``mass`` is the mass per charge of particles that all have the energy ``ratio`` per charge.
    ``weightless`` keeps the beams, switches their gravity off and tunes the detector anew. Besides what
    ``charge_clock.ClosedSystem`` needs, the result holds

    - ``gap``: beat period of the two waves minus the time of light, on the bare handle;
    - ``weight``: gravitational radius squared of the energy inside ``|s| < b``, over b^2;
    - ``strain``: stretch along s at the centre of the neck, and the relative growth of its tension;
    - ``layer``: pressure of the support's layer along the sphere at the mouth, times ``8 pi G_5``;
    - ``reads``, ``still_reads``: what one round trip of a unit charge and the charge at rest read;
    - ``v``, ``angle``: the pattern that one round trip reads, and the angle it turns the detector by;
    - ``defects``: what each wave gains on the detector per round trip, less whole turns.
    """
    h = handle(a, refine=refine, layer=layer)
    speed = math.sqrt(1 - (mass / ratio) ** 2)

    def late(energy):
        o = waves(h, -1, energy, gravity)
        return 2 * math.pi / (o["omega"][1] - o["omega"][0]) - 2 * o["dx"].sum() / speed
    left = float(late(0.0))
    if left <= 0:
        raise ValueError("The mass alone delays the beams by more than the gap.")
    design = float(newton(late, 0.0, x1=1e-3, tol=1e-14))
    crest, energy, felt = design / ratio, scale * design, 0.0 if weightless else gravity
    stretch = load(h, energy, gravity)[0]
    edge = at_mouth(h, np.log(stretch))[0]
    p = dict(a=a, b=h["b"], handle=h, ratio=ratio, gamma=ratio / mass if mass else None, speed=speed,
             crest=crest, energy=energy, gravity=felt, gap=left + 2 * h["L"] * (1 / speed - 1),
             strain=float(stretch[0]) - 1, layer=2 * math.tan(a) * edge * math.exp(-edge) if layer else 0.0)

    def seen(o):
        """The handle as beams and waves see it, and what the beams read there."""
        L, omega, x, w = float(o["dx"].sum()), o["omega"][:count], o["x"], o["dx"] / o["clock"]
        density, beat = 2 * w / o["radius"] ** 3, omega - 2.5
        still, loop = neutral_flux(a, h["s"], crest * L), float(density.sum())
        drive = math.sqrt(2.5 / loop) / 2 / np.sqrt(omega) * o["phi"][:, :count] * density[:, None]
        return dict(L=L, period=2 * L / speed, loop=loop, q=crest * L, s=x, w=w, rho=o["radius"], still=still, beat=beat,
                    reads=np.sum(drive * window(beat, x[:, None]), axis=0), still_reads=(still @ drive) * window(beat, L),
                    turns=2 * L / speed * omega - 2 * math.pi * np.arange(count))
    p.update(seen(waves(h, -1, design, felt)))
    read = reading(p, *profile(p, 400)[:2]).real
    p["angle"] = float(np.linalg.norm(read))
    p["v"], p["contacts"] = read / p["angle"], math.pi / 2 / p["angle"]
    softening = SOFTENING / 2 * (2 * crest / p["b"]) ** 2 * 3 / 8             # 3/8 is the mean of the profile squared
    p["frequency"] = float(p["v"] ** 2 @ p["turns"]) / p["period"] / (1 - softening)
    odd, even, bare = (waves(h, *k) for k in ((-1, energy, felt), (1, energy, felt), (-1, 0.0, felt)))
    p.update(seen(odd), odd=(odd["omega"], odd["phi"]), even=(even["omega"], even["phi"]))
    p["defects"] = p["turns"] - p["frequency"] * (1 - softening) * p["period"]
    p["weight"] = 4 * gravity * energy * float(np.interp(h["b"], h["s"], p["s"])) / h["b"] ** 2
    p["pull"] = pull(h, {key: bare[key][:, :count] for key in ("phi", "slope")}, felt)
    return p


def profile(p: Dict, shells: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Lead, charge and energy of the shells of one beam. The lead is the distance ahead of the crest."""
    y = ((np.arange(shells) + 0.5) / shells * 2 - 1) * p["L"]
    each = 2 * p["L"] / shells
    return y, p["crest"] * (1 + np.cos(math.pi * y / p["L"])) / 2 * each, np.full(shells, p["energy"] * each)


def reading(p: Dict, lead, charge) -> np.ndarray:
    """What one round trip reads of each wave, with the phases that the leads give."""
    return p["reads"] * (np.exp(1j * np.multiply.outer(p["beat"], lead)) @ charge) + p["still_reads"]


def calculated_shares(p: Dict, trips: int, *, shells: int = 96, delay: float = 0.0) -> Dict[str, np.ndarray]:
    """Share in the detector after each round trip, without a simulation in time. For light-like beams.

    The shells are a list of leads and energies. Per round trip the waves and the detector exchange what
    ``reading`` says, and every pair of shells pushes and delays each other. With z the difference of the
    leads and ``T(r) = int_r^L ds / rho^3``, ``U(r) = int_r^L T ds``, a shell of energy P and charge q

    - gains ``sign(z) (q q' - 2 gravity P P') (T(|z| / 2) - T(L - |z| / 2))``;
    - is delayed by ``4 gravity P' (U(|z| / 2) + U(L - |z| / 2))``.

    Even beams are part of the handle, so only the rest of their delay counts. Uneven beams also mix the
    waves through ``pull``. What the exchange itself does to the beams is left out.
    """
    lead, charge, energy = profile(p, shells)
    start, even, L, h, gravity, n = lead, energy, p["L"], p["handle"], p["gravity"], len(p["v"])
    T = np.sum(h["w"] / h["rho"] ** 3) - integral(h, h["rho"] ** -3.0)
    U = np.sum(h["w"] * T) - integral(h, T)
    root, apart = np.sqrt(p["odd"][0][:n]), np.subtract.outer(p["beat"], p["beat"])
    X, P = p["pull"]
    mix = np.einsum("nij,nij->ij", window(apart, h["s"][:, None, None]), X / np.outer(root, root) + P * np.outer(root, root))
    np.fill_diagonal(mix, 0)                                    # even beams have shifted the frequencies

    def near():
        """Signed lead of each shell over each other shell, and half its size."""
        z = (np.subtract.outer(lead, lead) + L) % (2 * L) - L
        return np.sign(z), np.abs(z) / 2

    def push():
        sign, r = near()
        k = sign * (np.interp(r, h["s"], T) - np.interp(L - r, h["s"], T))
        return charge * (k @ charge) - 2 * gravity * energy * (k @ energy)

    def late(amount):
        r = near()[1]
        return 4 * gravity * ((np.interp(r, h["s"], U) + np.interp(L - r, h["s"], U)) @ amount)
    usual, turn = late(even), np.exp(-1j * p["defects"])
    z, held, shares = p["v"] * np.exp(1j * p["odd"][0][:n] * delay), 0j, []
    for _ in range(trips):
        g = reading(p, lead, charge)
        angle = np.linalg.norm(g)
        g, cos, sin = g / angle, math.cos(angle), math.sin(angle)
        found = g @ z
        z, held = z + g.conj() * ((cos - 1) * found - 1j * sin * held), cos * held - 1j * sin * found
        shares.append(abs(held) ** 2)
        energy = energy + push() / 2
        lead = lead + usual - late(energy)
        energy = energy + push() / 2
        values, vectors = np.linalg.eigh(mix * (np.exp(-1j * np.multiply.outer(apart, lead)) @ energy))
        z = turn * (vectors @ (np.exp(-1j * values) * (vectors.conj().T @ z)))
    return dict(share=np.array(shares), shift=lead - start, energy=energy / even)


def ripple_growth(p: Dict, k: float) -> float:
    """Rate per round trip at which a small ripple ``exp(i k y)`` of even beams grows. Zero without mass.

    With ``G = (8 gravity energy / k) int_0^L sin^2(k s) / rho^3 ds`` and ``D = period / gamma^2``, a shift
    xi and a relative gain q of energy change per round trip by ``i G xi + (D - G / k) q`` and
    ``G k xi + i G q``. So the ripple turns by G and grows by ``sqrt(G (k D - G))``. The limit of short ripples
    is ``sqrt(4 gravity energy D int_0^L ds / rho^3)``. Use ``k = math.inf`` for it: the nodes do not resolve
    ``sin^2(k s)`` for large k, and such a k is refused.
    """
    if p["gamma"] is None:
        return 0.0
    h, points = p["handle"], len(p["handle"]["partial"])
    if math.isinf(k):
        whole = float(np.sum(h["w"] / h["rho"] ** 3))
        return math.sqrt(4 * p["gravity"] * p["energy"] * p["period"] * whole) / p["gamma"]
    if k * np.max(h["w"].reshape(-1, points).sum(axis=1)) > points:
        raise ValueError("The mesh does not resolve such short ripples. Refine it, or use the limit k = math.inf.")
    G = 8 * p["gravity"] * p["energy"] / k * float(np.sum(h["w"] * np.sin(k * h["s"]) ** 2 / h["rho"] ** 3))
    return math.sqrt(max(G * (k * p["period"] / p["gamma"] ** 2 - G), 0.0))


class LightBeams(ClosedSystem):
    """The closed system with beams in place of clouds and with their gravity.

    Everything runs on the handle that carries the even beams, in optical coordinates. So light has
    speed 1, and only the uneven part E of the beams' energy acts here. It has the Hamiltonian

        - gravity loop int E^2 / rho^3 ds + sum_n E_n (X_nij x_i x_j + P_nij p_i p_j)

    with X and P from ``pull`` and x, p the lowest odd waves. The step is the symplectic splitting of
    ``ClosedSystem`` with one midpoint step of this Hamiltonian in the middle of the free motion.
    """

    def __init__(self, p: Dict, action: float = 0.0, phase: float = 0.0, *, delay: float = 0.0,
                 dt: float = 0.02, shells: int = 96, thickness: float = 0.16):
        super().__init__(p, action, phase, delay=delay, dt=dt, shells=shells, thickness=thickness)
        self.still = np.r_[-p["still"][::-1], p["still"]]           # even by volume on the bare handle
        for wave in self.waves:
            wave[4] = self.turn(wave[0], 0.5)
        h, self.half, self.n = p["handle"], len(p["s"]), p["pull"][0].shape[1]
        self.stiffness = 4 * p["gravity"] * h["w"] / h["rho"] ** 3 * h["lag"]
        self.pulls = [z.reshape(self.half, -1) for z in p["pull"]]
        self.even = np.sum(np.abs(self.P)) / 2 / self.L * p["s"]

    def place_charges(self, shells: int):
        lead, charge, energy = profile(self.p, shells)
        self.way = np.repeat([1.0, -1.0], shells)
        self.X = self.way * (np.tile(lead, 2) - self.L)             # the crests start at the equator
        self.charge, energy = np.tile(charge, 2), np.tile(energy, 2)
        self.mass = 0 * energy if self.p["gamma"] is None else energy / self.p["gamma"]
        self.P = self.way * energy * self.p["speed"]

    def uneven(self, X, P):
        """E at the nodes ``s >= 0`` less that of even beams, and the contacts of shells and nodes."""
        flux, contact = self.flux(self.way * P, X)
        return (flux[self.half:] - flux[:self.half][::-1]) / 2 - self.even, contact

    def gravity_rates(self, X, P, x, p):
        """Rates of change of X and P of the shells and of x and p of the lowest odd waves."""
        E, contact = self.uneven(X, P)
        rate = self.pulls[0] @ np.outer(x, x).ravel() + self.pulls[1] @ np.outer(p, p).ravel() - self.stiffness * E
        speed, force = self.act(self.on_nodes(rate), contact, P)
        on_x, on_p = ((E @ z).reshape(self.n, self.n) for z in self.pulls)
        return self.way * speed, force, 2 * on_p @ p, -2 * on_x @ x

    def on_nodes(self, rate):
        """dH / d flux on all nodes, from dH / dE at the nodes ``s >= 0``."""
        return np.r_[-rate[::-1], rate] / 2

    def act(self, rate, contact, P):
        """Speed (along each shell's way) and force of the shells if ``rate`` is dH / d flux on all nodes."""
        shell, node, below, bump, end = contact
        everywhere = np.tile(rate, 3)
        beyond = np.r_[np.cumsum(everywhere[::-1])[::-1], 0]
        speed = beyond[end] + np.bincount(shell, everywhere[node] * below, len(P))
        return speed, self.way * P * np.bincount(shell, everywhere[node] * bump, len(P))

    def gravitate(self, h: float):
        if not self.p["gravity"]:
            return
        _, _, x, p, _ = self.waves[0]
        start = self.X, self.P, x[:self.n].copy(), p[:self.n].copy()
        middle = [z + h / 2 * rate for z, rate in zip(start, self.gravity_rates(*start))]
        self.X, self.P, x[:self.n], p[:self.n] = (z + h * rate for z, rate in zip(start, self.gravity_rates(*middle)))

    def drift(self, h: float):
        super().drift(h / 2)
        self.gravitate(h)
        super().drift(h / 2)

    def running(self) -> bool:
        return bool(np.all(self.way * self.P > self.mass))

    def weight(self) -> float:
        """Gravitational radius squared of the beams' energy inside ``|s| < b``, over b^2.

        The largest value while the beams pass once in their present shape.
        """
        edge = float(np.interp(self.p["b"], self.p["handle"]["s"], self.p["s"]))
        centre = np.linspace(-self.L, self.L, 400, endpoint=False)
        z = (np.subtract.outer(centre, self.way * self.X) + self.L) % (2 * self.L) - self.L

        def below(x):
            u = np.clip(x / self.thickness, -1, 1)
            return 0.5 + u * (15 - u * u * (10 - 3 * u * u)) / 16
        inside = (below(z + edge) - below(z - edge)) @ (self.way * self.P)
        return self.p["gravity"] * float(np.max(inside)) / self.p["b"] ** 2

    def energies(self) -> Dict[str, float]:
        """``gravity`` is the energy of the uneven beams' field, ``pull`` that of the waves in it."""
        out = super().energies()
        _, _, x, p, _ = self.waves[0]
        x, p, E = x[:self.n], p[:self.n], self.uneven(self.X, self.P)[0]
        rate = self.pulls[0] @ np.outer(x, x).ravel() + self.pulls[1] @ np.outer(p, p).ravel()
        out["gravity"], out["pull"] = -float(self.stiffness @ E ** 2) / 2, float(E @ rate)
        out["total"] += out["gravity"] + out["pull"]
        return out


def stiffness(power: float) -> float:
    """How firmly the support pushes the neck back, over the pull of gravity, if its tension is ``~ rho^-power``.

    Let the net energy E pass the neck. The ts equation ``3 rho' dA/dt / (A rho) = flow`` has no solution at the
    centre of a neck at rest, where ``rho' = 0``. So the neck slides in its support by ``d = gravity E / (2 b)``.
    If the support moves by d as a whole, the light's delay changes along s by

        gravity E (2 / rho^3 - (1 + power) b / (2 rho^4)).

    The first term is gravity. It sends still more energy through the neck. The second is the support's.
    The result is the ratio of their integrals for a small neck. At a = 0.26 the mouths lower it by 1 per cent.
    The way the support ends there can raise it by up to ``8 b tan(a) / (pi (1 + power))``, 0.6 per cent for
    power 6. Below 1, any difference between two beams runs away.
    """
    return math.pi * (1 + power) / 16


def runaway(p: Dict, power: float) -> float:
    """Rate per time at which a difference between the two beams grows, for ``b * rate << 1``. Zero if it does not.

    With the net energy Q that has passed, each passage changes the difference D of the two energy flows, over
    ``energy``, by ``2 x Q / energy``, and ``dQ / dt = energy (D_in + D_out) / 2``. So
    ``rate tanh(rate period / 2) = x``.
    """
    h = p["handle"]
    x = 8 * p["gravity"] * p["energy"] * (1 - stiffness(power)) * float(np.sum(h["w"] / h["rho"] ** 3))
    return brentq(lambda s: s * math.tanh(s * p["period"] / 2) - x, 0, x + 1 / p["period"] + 1) if x > 0 else 0.0


class SlidingNeck(LightBeams):
    """``LightBeams`` with the gravity of the difference between the two beams.

    The detector takes energy from one beam while it gives energy to the other, so net energy passes the neck.
    ``LightBeams`` leaves the gravity of that out. Let D(s) be the difference part of the energy between the neck
    and s, less the net energy that has passed the neck. To first order Einstein's equations add the energy

        - gravity loop int D^2 / rho^3 ds + stiffness gravity <D>^2 loop int ds / rho^3

    with the mean <D> over the neck, weighted by ``rho^-spread``. For the same D all over the neck this is Einstein's
    result for a support that slides as a whole. For another D the mean is a choice. The net energy that has passed
    has a conjugate, the time ``gap`` between the two ends of the loop. A shell that passes the equator is shifted
    by it. The weight of the electric field between the beams is left out, as in ``LightBeams``.
    """

    def __init__(self, p: Dict, action: float = 0.0, phase: float = 0.0, *, power: float = 6.0, spread: float = 4.0,
                 **options):
        super().__init__(p, action, phase, **options)
        core = p["handle"]["w"] / p["handle"]["rho"] ** spread
        self.core, self.reply = core / core.sum(), stiffness(power) * self.stiffness.sum()
        self.turns, self.gap, self.gap_rate, self.passed = np.floor(self.X / (2 * self.L) + 0.5), 0.0, 0.0, 0.0
        self.uneven(self.X, self.P)
        self.passed = float(self.core @ self.D)

    def uneven(self, X, P):
        flux, contact = self.flux(self.way * P, X)
        below, above = flux[:self.half][::-1], flux[self.half:]
        self.D = (above + below) / 2 + (self.way * P) @ self.turns - self.passed
        return (above - below) / 2 - self.even, contact

    def on_nodes(self, rate):
        more = self.reply * (self.core @ self.D) * self.core - self.stiffness * self.D
        self.gap_rate = float(more.sum())
        return super().on_nodes(rate) + np.r_[more[::-1], more] / 2

    def act(self, rate, contact, P):
        speed, force = super().act(rate, contact, P)
        return speed - 1.5 * self.gap_rate, force

    def drift(self, h: float):
        ClosedSystem.drift(self, h / 2)
        self.cross()
        self.gravitate(h)
        self.gap += h * self.gap_rate
        ClosedSystem.drift(self, h / 2)
        self.cross()

    def cross(self):
        """Shells that pass the equator carry their energy to the other end of the loop, where the clock differs."""
        now = self.way * self.X > (2 * self.way * self.turns + 1) * self.L
        if np.any(now):
            self.passed += float(np.sum(self.P[now]))
            self.X = np.where(now, self.X + self.gap, self.X)
            self.turns = self.turns + np.where(now, self.way, 0)

    def energies(self) -> Dict[str, float]:
        out = super().energies()                                    # which also brings D up to date
        more = float(self.reply * (self.core @ self.D) ** 2 - self.stiffness @ self.D ** 2) / 2
        out["gravity"] += more
        out["total"] += more
        return out

    def imbalance(self) -> float:
        """Largest difference between two shells that mirror each other, over the mean energy."""
        energy = np.abs(self.P).reshape(2, -1)
        return float(np.max(np.abs(energy[0] - energy[1])) / np.mean(energy))

    def pairs(self) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
        """Canonical coordinates and momenta of the waves, the detector, and the beams with the neck.

        For two weak disturbances of the same beams, ``sum(q1 p2 - p1 q2)`` is conserved and is a sum over the
        parts. If two packets are a quarter period apart, half of it is the packet's action. So half of a part's
        sum is the action of that part. The shells are followed through all their turns round the loop.
        """
        turns = self.way * self.turns
        (_, _, x, p, _), (_, _, y, r, _) = self.waves
        return dict(waves=(np.r_[x, y], np.r_[p, r]), detector=(np.r_[self.theta], np.r_[self.Pi]),
                    beams=(np.r_[self.X - turns * self.gap, self.passed - turns @ self.P], np.r_[self.P, self.gap]))


def tune(p: Dict, power: float, *, trips: int = 30, rounds: int = 4, modes: int = 6, **options) -> float:
    """The detector's own frequency that keeps it in step with the waves although the beams' difference loads it.

    The beams first run for half a transfer, without a packet. Then the detector is excited weakly. Its phase per
    round trip, from a fit of a few ``modes`` to ``trips`` round trips, is set to what the waves need.
    """
    beams = SlidingNeck(p, power=power, **options)
    for _ in range(round(p["contacts"] / 2)):
        beams.round_trip()
    wanted, w, small = float(p["v"] ** 2 @ p["turns"]), p["frequency"], 1e-6 * p["b"] ** 3
    for _ in range(rounds):
        system = copy.deepcopy(beams)
        system.p, system.spring = dict(p, frequency=w), w ** 2 / p["loop"]
        system.Pi += math.sqrt(2 * small * w / p["loop"])
        seen = []
        for n in range(trips + 1):
            if n:
                system.round_trip()
            seen.append(system.Pi + 1j * w / p["loop"] * system.theta)
        seen = np.array(seen)
        rows = np.array([seen[i:i + modes] for i in range(len(seen) - modes)])
        roots = np.roots(np.r_[1, -lstsq(rows, seen[modes:])[0][::-1]])
        parts = lstsq(np.vander(roots, len(seen), increasing=True).T, seen)[0]
        turn = np.angle(roots[np.argmax(np.abs(parts))] * np.exp(-1j * wanted))
        w -= float(turn) / p["period"]
    return w
