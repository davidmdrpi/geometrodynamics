"""A neutral field read by the handle's gauge holonomy, with the local Gauss law solved.

The action is ``-Z(phi) F^2 / 4`` plus a neutral conformal scalar on a rigid handle.
In the S^3-symmetric sector the only electric variable is the flux
``Phi(s, t) = rho^3 Z E_s``. Gauss and Ampere give ``d_s Phi = charge`` and
``d_t Phi = -current``: the flux follows the charges at once and has no waves. What is left is
one constant ``Pi``, the flux round the loop, conjugate to the holonomy theta. So

    H = (1/2) loop integral of (Pi + Phi)^2 / (rho^3 Z(phi)) ds + H_scalar,

exactly. With ``Z = 1 + g phi + ...`` the quadratic part is

    C Pi^2 / 2 - g Pi int Phi phi / rho^3 + (zeta / 2) g^2 int Phi^2 phi^2 / rho^3,

``C = int ds / rho^3`` and ``zeta = 1 - Z''/(2 g^2)``: 1 for linear Z, 1/2 for an exponential,
0 for linear 1/Z. The detector couples through its momentum. A potential for theta is supplied.

``geometric`` contacts use the interaction ``g theta_dot int f eta . grad phi`` instead, with
eta the harmonic one-form. It gives ``-Pi <h, phi>`` and the square ``<h, phi>^2 / 2``.
"""

from __future__ import annotations

import math
from typing import Callable, Dict, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.special import erf

from .antipodal_complex_structure import _segments, handle_geometry
from .holonomy_detector import loop_constant

FREQUENCY = {-1: 2.5, 1: 1.5}


def spherical_modes(a: float, reflection: int, omega_max: float, *, refine: int = 1,
                    order: int = 12, complete: bool = False) -> Dict[str, np.ndarray]:
    """k = 0 modes that are odd (-1) or even (+1) across the neck and about the equator.

    ``phi[i, j]`` is mode j at node i of the half circle ``s >= 0``, normalised over the whole
    circle with weight rho^3. ``w`` are weights for ds over the whole circle. ``complete`` keeps
    every mode of the mesh, also those above omega_max. A static response needs them.
    """
    b, S = handle_geometry(a)
    x, weight = np.polynomial.legendre.leggauss(order + 8)
    nodes = np.cos(math.pi * np.arange(order, -1, -1) / order)
    inverse = np.linalg.inv(np.polynomial.legendre.legvander(nodes, order))
    shape = np.polynomial.legendre.legvander(x, order) @ inverse
    slope = np.polynomial.legendre.legval(
        x, np.polynomial.legendre.legder(np.eye(order + 1), axis=0)).T @ inverse
    pieces = _segments(a, False, omega_max, refine)
    size = sum(len(piece[0]) - 1 for piece in pieces) * order + 1
    K, M = np.zeros((size, size)), np.zeros((size, size))
    rows, points, lengths, radii, start = [], [], [], [], 0
    for index, (edges, measure, radius, potential) in enumerate(pieces):
        for left, right in zip(edges[:-1], edges[1:]):
            half = (right - left) / 2
            y = left + half * (x + 1)
            ds, r, block = measure(y), radius(y), slice(start, start + order + 1)
            K[block, block] += (slope.T * (weight / half / ds * r ** 3)) @ slope
            K[block, block] += (shape.T * (weight * half * ds * r ** 3 * potential)) @ shape
            M[block, block] += (shape.T * (weight * half * ds * r ** 3)) @ shape
            row = np.zeros((len(x), size))
            row[:, block] = shape
            rows.append(row)
            points.append(b * np.sinh(y) if index == 0 else S + np.arcsin(np.clip(r, 0, 1)) - a)
            lengths.append(2 * weight * half * ds)
            radii.append(r)
            start += order
    keep = slice(1, -1) if reflection < 0 else slice(0, None)
    values, vectors = eigh(M[keep, keep], K[keep, keep],
                           subset_by_value=None if complete else (omega_max ** -2, np.inf))
    up = np.argsort(-values)
    values, vectors = values[up], vectors[:, up]
    return dict(omega=1 / np.sqrt(values), s=np.concatenate(points), w=np.concatenate(lengths),
                rho=np.concatenate(radii), reflection=reflection,
                phi=np.vstack(rows)[:, keep] @ (vectors / np.sqrt(2 * values)))


def shell_flux(s, position: float, thickness: float, reflection: int) -> np.ndarray:
    """Flux between charge shells of Gaussian thickness that were moved apart to ``+-position``.

    With ``d_s Phi = charge``. Odd: charge -2 stays at the centre, +1 goes to each side.
    Even: +1 and -1 go to opposite sides. Both vanish at position 0 and tend to a flux of
    size 1 between the shells.
    """
    x = np.asarray(s) / (math.sqrt(2) * thickness)
    d = position / (math.sqrt(2) * thickness)
    if reflection < 0:
        return (erf(x - d) + erf(x + d)) / 2 - erf(x)
    return (erf(x + d) - erf(x - d)) / 2


def geometric_slope(a: float, s, rho) -> np.ndarray:
    """``f'`` in the neck for the even profile ``f = b^2 / rho^2``, and outside for ``rho = sin``."""
    b, S = handle_geometry(a)
    s = np.asarray(s)
    drho = np.where(s < S, s / rho, np.cos(a + s - S))
    return -2 * b * b * drho / rho ** 3


def contact(a: float, modes: Dict, tau: float, *, kind: str = "shells", held: bool = False,
            reach: float = 4.0, steps: int = 20, distance: float = 1.0) -> Dict:
    """One contact on its time grid: ``load[t, j] = int Phi phi_j / rho^3`` and the flux itself.

    Shells move as ``X(t) = distance tau exp(-t^2 / 2 tau^2)``, at most 0.61 distance times the
    speed of light. ``held`` keeps the farthest shape and pulses its size instead, as does "geometric".
    """
    b = handle_geometry(a)[0]
    t = np.linspace(-reach, reach, int(2 * reach * steps) + 1) * tau
    pulse = np.exp(-(t / tau) ** 2 / 2)
    if kind == "geometric":
        shape = geometric_slope(a, modes["s"], modes["rho"]) * modes["rho"] ** 3
        flux = pulse[:, None] * shape
    elif kind == "shells":
        def profile(x):
            return shell_flux(modes["s"], x, b / 4, modes["reflection"])
        flux = (pulse[:, None] * profile(distance * tau) if held
                else np.array([profile(distance * tau * p) for p in pulse]))
    else:
        raise ValueError("kind must be 'shells' or 'geometric'")
    density = modes["w"] / modes["rho"] ** 3
    return dict(t=t, flux=flux, load=(flux * density) @ modes["phi"], density=density,
                phi=modes["phi"], omega=modes["omega"], loop=1 / loop_constant(a)[0],
                geometric=kind == "geometric")


def contact_vector(one: Dict, frequency: float) -> Tuple[np.ndarray, float]:
    """``(v, norm)``: the unit vector that a single weak contact reads, detector turning included."""
    t = one["t"]
    phase = np.cos(np.outer(t, one["omega"] - frequency))
    raw = (t[1] - t[0]) * np.sum(one["load"] * phase, axis=0) / np.sqrt(one["omega"])
    norm = float(np.linalg.norm(raw))
    return raw / norm, norm


def flux_contacts(one: Dict, frequency: float, *, zeta: float = 1.0, angle: float = math.pi / 4,
                  spacing: float = math.pi) -> Tuple[np.ndarray, np.ndarray]:
    """``(S, v)`` for three contacts at 0, spacing, 2 spacing. The detector's q is the loop flux Pi.

    A repeated schedule with N triples is ``matrix_power(S, N)`` at angle Theta/N.
    """
    omega, t = one["omega"], one["t"]
    v, norm = contact_vector(one, frequency)
    w = np.r_[omega, frequency]
    n, dt = len(w), t[1] - t[0]
    root = np.sqrt(omega)
    reached = np.max(np.abs(one["flux"]), axis=0) > 1e-13      # nodes the flux never reaches drop out
    values = one["phi"][reached] / root
    weights = one["flux"][:, reached] ** 2 * one["density"][reached] * one["loop"] / frequency

    def rotate(S, time):
        c, s = np.cos(w * time)[:, None], np.sin(w * time)[:, None]
        return np.vstack([c * S[:n] + s * S[n:], -s * S[:n] + c * S[n:]])
    S = rotate(np.eye(2 * n), t[0])
    for strength in (math.tan(angle / 2), math.sin(angle), math.tan(angle / 2)):
        size = strength / norm
        for step in range(len(t)):
            if step:
                S = rotate(S, dt)
            u = size * one["load"][step] / root
            field, detector = S[:n - 1], S[n - 1].copy()
            if one["geometric"]:
                square = np.outer(u, u @ field) / frequency
            else:
                square = (values.T @ ((zeta * size ** 2 * weights[step])[:, None] * (values @ field))
                          if zeta else 0.0)
            overlap = u @ field
            S[n:2 * n - 1] += dt * (np.outer(u, detector) - square)
            S[2 * n - 1] += dt * overlap
        S = rotate(S, spacing - (t[-1] - t[0]))
    return rotate(S, -t[0]), v                               # from t = 0 to exactly 3 spacing


def shell_energy(one: Dict, frequency: float, angle: float) -> float:
    """``g^2 U``: electrostatic energy U of the shells at their largest separation.

    For the strongest contact of a triple at ``angle``. A schedule fixes only the product of g
    and the charge, so U itself is known up to ``g^2``. U is lent by whatever moves the shells
    and comes back when they recombine.
    """
    norm = contact_vector(one, frequency)[1]
    coupling = math.sin(angle) / norm * math.sqrt(one["loop"] / frequency)
    return float(coupling ** 2 / 2 * np.max(one["flux"] ** 2 @ one["density"]))


def packet_amplitude(one: Dict, frequency: float) -> float:
    """Largest value of the scalar during a contact, for a free packet of unit action along v.

    Over all places, times of the contact and phases. An action J scales it by ``sqrt(J)``.
    ``Z = 1 + g phi`` must stay positive, so ``g sqrt(J)`` times this has to be below 1, and
    well below 1 for the quadratic Hamiltonian to hold.
    """
    v, omega = contact_vector(one, frequency)[0], one["omega"]
    waves = np.exp(-1j * np.outer(omega, one["t"])) * (v / np.sqrt(omega))[:, None]
    return math.sqrt(2) * float(np.max(np.abs(one["phi"] @ waves)))


def coherence(defect, triples: int) -> np.ndarray:
    """``(1/N) sum_n exp(-i n defect)`` for n = 0 ... N-1: what repetition does to one mode."""
    turn = np.exp(-1j * np.outer(np.arange(triples), np.asarray(defect, float)))
    return turn.mean(axis=0)


def first_order_response(one: Dict, frequency: float, triples: int = 1, *,
                         spacing: float = math.pi) -> Tuple[np.ndarray, np.ndarray]:
    """``(A, B)`` per unit angle, from the spectrum and one contact, up to a common phase.

    The detector ends with ``Theta sum_j (A_j z_j + B_j conj z_j)`` for weak contacts. A carries
    the difference frequencies ``omega_j - w_d`` and B the sums. Nothing is simulated.
    """
    v, norm = contact_vector(one, frequency)
    t, omega = one["t"], one["omega"]
    conjugate = (t[1] - t[0]) / norm / np.sqrt(omega) * np.sum(
        one["load"] * np.cos(np.outer(t, omega + frequency)), axis=0)

    def repeated(vector, beat):
        half = beat * spacing
        return (vector * np.exp(-1j * half) * np.cos(half / 2) ** 2
                * coherence(3 * half, triples))
    return repeated(v, omega - frequency), repeated(conjugate, -(omega + frequency))


def dephased_response(one: Dict, frequency: float, angle: float, triples: int, *,
                      spacing: float = math.pi) -> np.ndarray:
    """Row r with ``z_detector = r . z`` if every triple were an ideal exchange by ``angle / triples``.

    Exchanges and free phases over ``3 spacing`` are multiplied in chronological order. Only the
    phases of the free modes are wrong. What a simulation has beyond this comes from the contacts.
    """
    read = first_order_response(one, frequency, spacing=spacing)[0]
    n, size = len(read), np.linalg.norm(read)
    unit, turn = read / size, angle / triples * size
    step = np.eye(n + 1, dtype=complex)
    step[:n, :n] += (math.cos(turn) - 1) * np.outer(unit.conj(), unit)
    step[n, :n], step[:n, n], step[n, n] = math.sin(turn) * unit, -math.sin(turn) * unit.conj(), math.cos(turn)
    free = np.r_[np.exp(-3j * spacing * (one["omega"] - frequency)), 1.0]
    return np.linalg.matrix_power(free[:, None] * step, triples)[n, :n]


def dephasing_error(one: Dict, frequency: float, angle: float, triples: int, *,
                    spacing: float = math.pi) -> float:
    """Relative action error of ``dephased_response`` against the target."""
    v = contact_vector(one, frequency)[0]
    row = dephased_response(one, frequency, angle, triples, spacing=spacing)
    error = np.outer(row.conj(), row) - math.sin(angle) ** 2 * np.outer(v, v)
    return float(np.max(np.abs(np.linalg.eigvalsh(error)))) / math.sin(angle) ** 2


def flat_directions(monodromy: np.ndarray, basis) -> int:
    """dim H^1 for a flat bundle over a one-handle space: directions of the Lie algebra that
    the monodromy leaves alone. pi_1 is free on one generator, so nothing obstructs them."""
    basis = [np.asarray(x, complex) for x in basis]
    inverse = np.linalg.inv(monodromy)
    gram = np.array([[np.trace(x.conj().T @ y) for y in basis] for x in basis])
    rotated = np.array([[np.trace(x.conj().T @ monodromy @ y @ inverse) for y in basis]
                        for x in basis])
    action = np.linalg.solve(gram, rotated)
    return len(basis) - int(np.linalg.matrix_rank(action - np.eye(len(basis)), tol=1e-9))
