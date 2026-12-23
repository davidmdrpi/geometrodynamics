"""Two clouds of charge that circle the handle and work the flux detector by themselves.

``flux_detector`` moves its charges on a prescribed schedule. Here nothing is prescribed after the
start. The handle is rigid and everything is S^3-symmetric. With ``Z = exp(g phi)`` and a neutral
conformal scalar, the Hamiltonian is

    H = sum sqrt(m^2 + P^2) + (1/2) loop int (Pi + Phi)^2 exp(-phi) / rho^3 ds + H_scalar + K theta^2 / 2.

``Phi`` is the flux of the charges, ``d_s Phi = charge``. ``Pi`` is the flux round the loop and is
conjugate to the holonomy theta: the detector. ``phi`` stands for ``g phi``, so every energy and
action here is ``g^2`` times the real one, and g drops out of the dynamics.

Equal clouds run in opposite directions at almost the speed of light. A charge at rest, spread evenly
over the volume, makes the total zero. The clouds meet in the neck once per round trip, and only then
is there flux in the neck. A round trip takes ``2 L = pi - (4/3) a^3`` plus the delay of slower charges.
Waves refocus after pi, exactly on the round sphere and up to small phase errors (``defects``) here. So
the clouds return nearly in step with the waves because both circle the same space.
"""

from __future__ import annotations

import math
from typing import Dict, Optional

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import erf

from . import flux_detector as fd
from .antipodal_complex_structure import handle_geometry
from .holonomy_detector import loop_constant

SOFTENING = 0.75 - math.pi ** 2 / 16
BAND = 20.0                 # the packet's waves lie below this frequency


def step(x) -> np.ndarray:
    """Charge to the left of x in a unit Gaussian cloud."""
    return (1 + erf(np.asarray(x) / math.sqrt(2))) / 2


def neutral_flux(a: float, s, charge: float) -> np.ndarray:
    """Flux at ``s >= 0`` of the charge ``-2 charge`` at rest, spread evenly over the volume. Odd in s."""
    b, S = handle_geometry(a)
    s = np.asarray(s, float)
    x = np.minimum(s, S)
    r = np.hypot(x, b)
    chi = a + np.maximum(s - S, 0)
    volume = x * r ** 3 / 4 + 3 * b * b / 8 * (x * r + b * b * np.arcsinh(x / b))
    volume += np.cos(chi) ** 3 / 3 - np.cos(chi) - math.cos(a) ** 3 / 3 + math.cos(a)
    half = S * math.sin(a) ** 3 / 4 + 3 * b * b / 8 * (S * math.sin(a) + b * b * math.asinh(S / b))
    return -charge * volume / (half + math.cos(a) - math.cos(a) ** 3 / 3)


def passing_flux(p: Dict, s, t) -> np.ndarray:
    """Total flux at ``s >= 0`` while undeformed clouds pass, centred at ``+t`` and ``-t``, ``|t| <= L``."""
    q, width, turn = p["q"], p["width"], 2 * p["L"]
    s = np.asarray(s, float)
    clouds = sum(step((s - t + turn * m) / width) + step((s + t + turn * m) / width) for m in (-1, 0, 1))
    return q * (clouds - 3) + neutral_flux(p["a"], s, q)


def energy_loss(p: Dict, places: int = 141) -> np.ndarray:
    """Energy that a unit of charge loses to the clouds' own field in one passage, by place in the cloud.

    For light-like charges, summed over both halves of the loop. The total over a cloud is close to
    zero: energy moves from its back to its front.
    """
    x = np.linspace(-3.5, 3.5, places) * p["width"]
    weight = p["w"] / p["rho"] ** 3
    return np.array([-np.sum(weight * (passing_flux(p, p["s"], p["s"] - y) - passing_flux(p, p["s"], -p["s"] - y)))
                     for y in x])


def plan(a: float, *, charge: float = 0.25, width: float = 0.25, gamma: Optional[float] = 100.0,
         margin: float = 2.0, count: int = 20, samples: int = 800, refine: int = 1) -> Dict:
    """What the static handle fixes before a run. Nothing is searched and nothing is simulated.

    ``charge`` is q / b of each cloud and ``width`` its Gaussian width in s. ``gamma = None`` is the
    light-like limit ``H = P``. ``margin`` is the starting energy per charge over the calculated loss
    at the worst place in the cloud. The result holds

    - ``v``, ``angle``: the packet that one passage reads, and the angle it turns the detector by;
    - ``contacts``: passages for a complete transfer, ``pi / (2 angle)``;
    - ``defects``: phase errors of the modes per round trip;
    - ``frequency``: the detector's own frequency. It is set above 5/2 because the flux in the neck
      softens the detector for the time ``lost`` in each passage;
    - ``square``: phases that the square of the coupling gives the waves in one passage.
    """
    b, S = handle_geometry(a)
    odd, even = (fd.spherical_modes(a, r, 12.0, refine=refine, complete=True) for r in (-1, 1))
    p = dict(a=a, b=b, L=S + math.pi / 2 - a, loop=1 / loop_constant(a)[0], q=charge * b, width=width,
             gamma=gamma, s=odd["s"], w=odd["w"] / 2, rho=odd["rho"], odd=(odd["omega"], odd["phi"]),
             even=(even["omega"], even["phi"]), speed=1.0 if gamma is None else math.sqrt(1 - gamma ** -2))
    p["period"] = 2 * p["L"] / p["speed"]
    omega, phi = p["odd"][0][:count], p["odd"][1][:, :count]
    t = ((np.arange(samples) + 0.5) / samples * 2 - 1) * p["L"]
    flux = np.array([passing_flux(p, p["s"], x) for x in t])
    density = 2 * p["w"] / p["rho"] ** 3
    p["v"], norm = fd.contact_vector(dict(t=t, omega=omega, load=(flux * density) @ phi), 2.5)
    p["angle"] = norm / 2 * math.sqrt(2.5 / p["loop"])
    p["contacts"] = math.pi / 2 / p["angle"]
    defects = omega * p["period"] - math.pi * (2.5 + 2 * np.arange(count))
    mean = float(p["v"] ** 2 @ defects)
    p["defects"] = defects - mean
    x = np.linspace(-6, 6, 2001) * width
    slope = 2 * charge / (math.sqrt(2 * math.pi) * width) * np.exp(-(x / width) ** 2 / 2)
    p["lost"] = float(np.trapezoid(1 - (1 + SOFTENING * slope ** 2) ** -0.5, x))
    p["frequency"] = (2.5 * math.pi + mean) / (p["period"] - p["lost"])
    root = phi / np.sqrt(omega)
    p["square"] = sum((root.T * (f ** 2 * density)) @ root * np.cos(np.subtract.outer(omega, omega) * x)
                      for f, x in zip(flux, t)) * (t[1] - t[0]) / 4
    p["loss"] = float(np.max(energy_loss(p)))
    p["energy_per_charge"] = margin * p["loss"] * p["contacts"]
    return p


def shift_map(p: Dict, places: int = 160) -> np.ndarray:
    """Linear map, over one round trip, of a shift of the clouds along s. Added after the registered run.

    The state is the shift ``u`` and the energy gain per charge at each place of the clouds, then ``Pi``
    and ``theta``. Shifted clouds no longer cancel in the neck. Their flux ``-n u`` drives the detector,
    and the detector's flux changes the charges' energies in later passages. With mass, energy changes
    the arrival time, which closes the loop. The neck is a point with the softening of ``plan``, and the
    energies of the unshifted clouds stay fixed.
    """
    y = np.linspace(-4, 4, places) * p["width"]
    n = p["q"] * np.exp(-(y / p["width"]) ** 2 / 2) / math.sqrt(2 * math.pi) / p["width"]
    slip = 0.0 if p["gamma"] is None else 2 * p["period"] / p["energy_per_charge"] / p["gamma"] ** 2
    loop, w, dy = p["loop"], p["frequency"], y[1] - y[0]
    soft = loop / (1 + SOFTENING * (2 * n / p["b"]) ** 2)
    M = np.eye(2 * places + 2)
    Pi, theta = 2 * places, 2 * places + 1

    def turn(time):
        cos, sin = math.cos(w * time), math.sin(w * time)
        M[[Pi, theta]] = np.array([[cos, -w / loop * sin], [loop / w * sin, cos]]) @ M[[Pi, theta]]
    turn(p["period"] / 2 + y[0])
    for i in range(places):
        flux = -n[i] * M[i]
        M[places + i] += soft[i] * (M[Pi] + flux)
        M[theta] += dy * (soft[i] * (M[Pi] + flux) - loop * M[Pi])
        turn(dy if i < places - 1 else p["period"] / 2 - y[-1])
    M[:places] += slip * M[places:2 * places]
    return M


def growth(p: Dict) -> float:
    """Rate per round trip at which the fastest shift of the clouds grows. Zero for light-like charges."""
    return math.log(np.max(np.abs(np.linalg.eigvals(shift_map(p)))))


def frequency_shift(b: float, frequency: float, action: float) -> float:
    """Shift of the detector's frequency by its own flux, ``-w^2 J / (16 b^2)``, for ``b << 1``.

    ``Pi^2`` sources a static even field in the neck, which lowers the energy by ``Pi^4 / (12 b^6)``.
    """
    return -frequency ** 2 * action / (16 * b * b)


def capacity(x: float) -> float:
    """Largest share P that an exchange can move when the shift grows with P: ``1 - P = (x / 4)^2 P^3``.

    x is the shift for the full action, times the period, over the angle per contact.
    """
    return brentq(lambda P: (x / 4) ** 2 * P ** 3 - 1 + P, 0, 1)


def calculated_shares(p: Dict, action: float, contacts: int, *, square: bool = True) -> np.ndarray:
    """Share in the detector after each contact, from ``plan`` alone.

    Every passage is an exchange by ``angle``. The waves have their phase errors and the phases of the
    square, and the detector has the shift by its own flux.
    """
    n = len(p["v"])
    H = np.zeros((n + 1, n + 1))
    H[:n, :n] = np.diag(p["defects"]) + (p["square"] if square else 0)
    H[n, :n] = H[:n, n] = p["angle"] * p["v"]
    parts = 8
    move = expm(-1j * H / parts)
    turn = -1j * frequency_shift(p["b"], p["frequency"], action) * p["period"] / parts / 2
    z, shares = np.r_[p["v"], 0].astype(complex), []
    for _ in range(contacts):
        for _ in range(parts):
            z[n] *= np.exp(turn * abs(z[n]) ** 2)
            z = move @ z
            z[n] *= np.exp(turn * abs(z[n]) ** 2)
        shares.append(abs(z[n]) ** 2)
    return np.array(shares)


class ClosedSystem:
    """The scalar with both parities, the loop flux with its holonomy, and the two clouds.

    ``action`` is the packet's action. The packet has the shape ``plan["v"]`` and is focused on the neck
    ``delay`` after the clouds first meet there. Each cloud is a stack of ``shells`` with a smooth
    profile of half-width ``thickness``. Each shell moves by itself and shells can overtake each other.
    The forces are exact derivatives of the discrete Hamiltonian. The integrator is the symplectic
    splitting into free motion and interaction. Waves below ``BAND`` turn by the exact phase. Faster
    ones only follow the flux, and their step is chosen so that the static response is exact.
    """

    def __init__(self, p: Dict, action: float = 0.0, phase: float = 0.0, *, delay: float = 0.0,
                 dt: float = 0.005, shells: int = 100, thickness: float = 0.04):
        self.p, self.L, self.thickness = p, p["L"], thickness
        self.steps = math.ceil(p["period"] / dt)
        self.h = p["period"] / self.steps
        self.s = np.r_[-p["s"][::-1], p["s"]]
        self.unrolled = np.concatenate([self.s + 2 * self.L * m for m in (-1, 0, 1)])
        weight, still = p["w"] / p["rho"] ** 3, neutral_flux(p["a"], p["s"], p["q"])
        self.density, self.still = np.r_[weight[::-1], weight], np.r_[-still[::-1], still]
        self.spring = p["frequency"] ** 2 / p["loop"]
        self.waves = []                                                 # [omega, shape, x, p, turn]
        for omega, shape in (p["odd"], p["even"]):
            self.waves.append([omega, shape, np.zeros_like(omega), np.zeros_like(omega), self.turn(omega)])
        self.Pi = self.theta = 0.0
        if action:
            omega = p["odd"][0][:len(p["v"])]
            z = math.sqrt(action) * p["v"] * np.exp(1j * phase + 1j * omega * (p["period"] / 2 + delay))
            self.waves[0][2][:len(z)] = np.sqrt(2 / omega) * z.real
            self.waves[0][3][:len(z)] = np.sqrt(2 * omega) * z.imag
        self.place_charges(shells)

    def turn(self, omega, part: float = 1.0):
        """Rotation of the waves during this part of a step."""
        angle = omega * self.h
        angle = part * np.where(omega < BAND, angle, 2 * np.arctan(angle / 2))
        return np.cos(angle), np.sin(angle) / omega, np.sin(angle) * omega

    def place_charges(self, shells: int):
        """Two Gaussian clouds at the equator."""
        p = self.p
        spread = math.sqrt(p["width"] ** 2 - self.thickness ** 2 / 7)   # a shell's own variance is 1/7
        x = np.tile(np.linspace(-5, 5, shells), 2)
        self.way = np.repeat([1.0, -1.0], shells)                       # first the right-moving cloud
        self.charge = 2 * p["q"] * np.exp(-x ** 2 / 2) / np.sum(np.exp(-x ** 2 / 2))
        self.X = spread * x - self.way * self.L                         # both start at the equator
        energy = self.charge * p["energy_per_charge"]
        self.mass = 0 * energy if p["gamma"] is None else energy / p["gamma"]
        self.P = self.way * energy * p["speed"]

    def flux(self, amount, X):
        """Flux on all nodes if the shells sit at X and hold ``amount``, and the contacts of shells and nodes.

        A contact is a shell, an unrolled node inside it, the part of the shell below that node, and the
        profile there. Last comes the first node beyond each shell.
        """
        turns = np.floor(X / (2 * self.L) + 0.5)
        place, size = X - 2 * self.L * turns, len(self.unrolled)
        first = np.searchsorted(self.unrolled, place - self.thickness)
        end = np.searchsorted(self.unrolled, place + self.thickness)
        count = end - first
        shell = np.repeat(np.arange(len(place)), count)
        node = np.arange(len(shell)) + np.repeat(end - np.cumsum(count), count)
        u = (self.unrolled[node] - place[shell]) / self.thickness
        square = u * u
        below = 0.5 + u * (15 - square * (10 - 3 * square)) / 16
        flux = np.bincount(node, amount[shell] * below, size)
        flux += np.cumsum(np.bincount(end, amount, size + 1))[:size]
        total = flux.reshape(3, -1).sum(axis=0) - amount @ (1.5 + turns)
        return total, (shell, node, below, 15 / 16 / self.thickness * (1 - square) ** 2, end)

    def cloud_flux(self):
        """Flux of all shells on all nodes, and what the force needs: shells, nodes, profile."""
        total, (shell, node, _, profile, _) = self.flux(self.charge, self.X)
        return total, shell, node % len(self.s), profile

    def field(self):
        """``phi`` on all nodes. Odd waves change sign with s and even ones do not."""
        odd, even = (shape @ x for _, shape, x, _, _ in self.waves)
        return np.concatenate([(even - odd)[::-1], even + odd])

    def interaction(self):
        """Flux, the emf density ``(Pi + Phi) exp(-phi) / rho^3``, and the shells' data."""
        flux, *contact = self.cloud_flux()
        total = self.Pi + flux + self.still
        return total, total * np.exp(-self.field()) * self.density, contact

    def kick(self, h: float):
        total, emf, (shell, node, profile) = self.interaction()
        force = total * emf / 2
        half = len(force) // 2
        below, above = force[:half][::-1], force[half:]
        for (_, shape, _, momentum, _), sign in zip(self.waves, (-1, 1)):
            momentum += h * (shape.T @ (above + sign * below))
        self.theta += h * (np.sum(emf) - self.p["loop"] * self.Pi)      # the rest is in ``drift``
        self.P += h * self.charge * np.bincount(shell, emf[node] * profile, len(self.P))

    def drift(self, h: float):
        for wave in self.waves:
            _, _, x, momentum, (cos, over, times) = wave
            wave[2], wave[3] = cos * x + over * momentum, cos * momentum - times * x
        w, loop = self.p["frequency"], self.p["loop"]
        cos, sin = math.cos(w * h), math.sin(w * h)
        self.Pi, self.theta = cos * self.Pi - w / loop * sin * self.theta, cos * self.theta + loop / w * sin * self.Pi
        self.X += h * (self.way if self.p["gamma"] is None else self.P / np.hypot(self.mass, self.P))

    def round_trip(self):
        """From one meeting at the equator to the next, through one passage of the neck."""
        self.kick(self.h / 2)
        for i in range(self.steps):
            self.drift(self.h)
            self.kick(self.h if i < self.steps - 1 else self.h / 2)

    def running(self) -> bool:
        """Every shell still moves its own way at more than 0.71 of the speed of light."""
        return self.p["gamma"] is None or bool(np.all(self.way * self.P > self.mass))

    def detector_energy(self) -> float:
        return (self.p["loop"] * self.Pi ** 2 + self.spring * self.theta ** 2) / 2

    def odd_action(self) -> float:
        omega, _, x, momentum, _ = self.waves[0]
        return float(np.sum(momentum ** 2 / omega + omega * x ** 2) / 2)

    def energies(self) -> Dict[str, float]:
        """``electric`` contains the detector's ``C Pi^2 / 2``, so ``total`` adds only its spring."""
        total, emf, _ = self.interaction()
        odd, even = (float(np.sum(m ** 2 + (omega * x) ** 2) / 2) for omega, _, x, m, _ in self.waves)
        clouds = self.way * self.P if self.p["gamma"] is None else np.hypot(self.mass, self.P)
        out = dict(odd=odd, even=even, detector=float(self.detector_energy()),
                   electric=float(np.sum(total * emf) / 2), clouds=float(np.sum(clouds)))
        out["total"] = odd + even + out["electric"] + out["clouds"] + self.spring * self.theta ** 2 / 2
        return out


def evolve(p: Dict, action: float = 0.0, phase: float = 0.0, contacts: Optional[int] = None, **options) -> Dict:
    """Run the closed system. ``share`` and ``lost`` are the detector's gain and the odd waves' loss of
    action after each contact, over the packet's action. ``stopped`` is the first contact after which
    some shell was no longer ``running``, or None."""
    system = ClosedSystem(p, action, phase, **options)
    first, share, lost, stopped = system.energies(), [], [], None
    for n in range(1, (round(p["contacts"]) if contacts is None else contacts) + 1):
        system.round_trip()
        if not system.running():
            stopped = n
            break
        if action:
            share.append(system.detector_energy() / p["frequency"] / action)
            lost.append(1 - system.odd_action() / action)
    return dict(share=np.array(share), lost=np.array(lost), stopped=stopped, first=first,
                last=None if stopped else system.energies(), system=system)
