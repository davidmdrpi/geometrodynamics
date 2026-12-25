"""A neck made of geometry alone. An extra circle closes smoothly on it, and a magnetic flux holds it open.

Protocol: docs/smooth_neck_prereg.md. Results: docs/smooth_neck.md.

Space has a sphere S^3 of radius R, a circle of radius W, and the proper distance l from the neck:

    ds^2 = -N^2 dt^2 + dl^2 + W^2 dtheta^2 + R^2 dOmega_3^2,   0 <= theta < 2 pi.

At l = 0 the circle has shrunk to a point and W = l, as in polar coordinates around the centre of a plane. There R has
its smallest value b. Space ends there without an edge, so from outside the neck is a mirror and needs no brane.

Einstein's equations hold everywhere, with matter of positive energy only:

- The hole, from the neck to the mouth. It holds a three-form with the flux q through every sphere, and Lambda = 3:
  ``R^t_t = R^l_l = R^theta_theta = Lambda / 2 - 2 q^2 / R^6`` and ``R^S_S = Lambda / 2 + 2 q^2 / R^6``.
- A shell of dust, where the circle stops growing. N = 1 from here on.
- The volume with strings that are wound on the circle. It has W = const, and is a unit S^4 up to terms with q^2.
- At the equator R has its maximum. The other half of space is a copy with a second neck. Altogether this is S^2 x S^3.

``flux`` is Q = q^2 / b^4. In flat space, without Lambda, the hole is exactly

    N^2 = 1 - Q b^2 / R^2,   W^2 = (1 - b^2 / R^2) b^2 / (1 - Q),   dl^2 = dR^2 / ((1 - Q b^2 / R^2) (1 - b^2 / R^2)).
"""

from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from geometrodynamics.waves.light_beams import KALUZA_KLEIN

LAMBDA = 3.0
GRAVITY = 1.5 * KALUZA_KLEIN        # kappa: Einstein's equations are G = kappa T, with energies per unit S^3 and circle
RATE = dict(rtol=1e-11, atol=1e-14, method="DOP853")


def _hole(l, y, q2):
    """y = (ln N, its slope, W, its slope, R, its slope, optical distance)"""
    n, dn, W, dW, R, dR, _ = y
    pull, flux = LAMBDA / 2, 2 * q2 / R ** 6
    return [dn, -dn * (dn + dW / W + 3 * dR / R) - pull + flux, dW, W * (flux - pull) - dW * (dn + 3 * dR / R),
            dR, R * (2 / R ** 2 - pull - flux) - dR * (dn + dW / W + 2 * dR / R), np.exp(-n)]


def _tip(b, q2, l=1e-7):
    """Series around the neck, at the distance ``l b``. N is 1 on the neck here."""
    l, pull, flux = l * b, LAMBDA / 2, 2 * q2 / b ** 6
    out = 2 / b - (pull + flux) * b
    return l, [(flux - pull) * l * l / 4, (flux - pull) * l / 2, l, 1.0, b + out * l * l / 4, out * l / 2, l]


def _volume(l, y, q2, wound):
    """y = (W, its slope, R, its slope, optical distance) with N = 1, held by dust or by wound strings"""
    W, dW, R, dR, _ = y
    flux = 2 * q2 / R ** 6
    rest = LAMBDA / 2 - flux
    circle, sphere = (0.0, LAMBDA / 2 + flux + rest) if wound else (4 / 3 * rest, LAMBDA / 2 + flux + rest / 3)
    return [dW, -circle * W - 3 * dW * dR / R, dR, R * (2 / R ** 2 - sphere) - dR * (dW / W + 2 * dR / R), 1.0]


def static_neck(b: float, flux: float) -> Dict:
    """The static closed space with a neck of radius ``b``. All lengths are in units of the volume's radius.

    The mouth is where N is largest. ``circle`` is W in the volume, ``light`` the time that light needs from the neck
    to the equator. Then a round trip takes ``2 light``.
    """
    q2 = flux * b ** 4

    def top(l, y, q2):
        return y[1] if l > 1e-3 * b else 1.0

    def equator(l, y, *_):
        return y[3]

    top.terminal, top.direction, equator.terminal, equator.direction = True, -1, True, -1
    l0, y0 = _tip(b, q2)
    hole = solve_ivp(_hole, (l0, 3), y0, args=(q2,), events=top, dense_output=True, **RATE)
    if not len(hole.t_events[0]):
        raise ValueError("this neck has no mouth")
    lm = float(hole.t_events[0][0])
    n, _, W, dW, R, dR, x = hole.sol(lm)
    start = [W, dW, R, dR, x * math.exp(n)]
    dust = solve_ivp(_volume, (lm, lm + 3), start, args=(q2, False), events=equator, dense_output=True, **RATE)

    ends = np.linspace(lm, dust.t[-1], 40)[:-1]             # the dust ends where the circle has stopped growing
    slope = [dust.sol(l)[1] for l in ends]
    turn = next((i for i in range(len(ends) - 1) if slope[i] > 0 >= slope[i + 1]), None)
    if turn is None:
        raise ValueError("the circle does not stop growing in this volume")
    la = brentq(lambda l: dust.sol(l)[1], ends[turn], ends[turn + 1], xtol=1e-14)
    volume = solve_ivp(_volume, (la, la + 5), dust.sol(la), args=(q2, True), events=equator, dense_output=True, **RATE)
    return dict(b=b, flux=flux, q2=q2, lapse=math.exp(-n), mouth=float(R), outer=float(dust.sol(la)[2]),
                equator=float(volume.y[2, -1]), circle=float(volume.y[0, -1]), circle_at_mouth=float(W),
                light=float(volume.y[4, -1]), ends=(lm, float(la), float(volume.t[-1])),
                solutions=(hole.sol, dust.sol, volume.sol))


def fields(p: Dict, l: np.ndarray) -> Dict[str, np.ndarray]:
    """N, W, R, the slopes of W and R, the optical distance, Ricci's scalar, and the energies of dust and strings."""
    l = np.atleast_1d(np.asarray(l, float))
    names = ("N", "W", "R", "dW", "dR", "x", "dust", "strings")
    out = {name: np.zeros_like(l) for name in names}
    for region, (low, high) in enumerate(zip((-1.0,) + p["ends"][:2], p["ends"][:2] + (math.inf,))):
        here = (l > low) & (l <= high)
        if not here.any():
            continue
        y = p["solutions"][region](l[here])
        if region == 0:
            values = (np.exp(y[0]) * p["lapse"], y[2], y[4], y[3], y[5], y[6] / p["lapse"], 0.0, 0.0)
        else:
            rest = (LAMBDA / 2 - 2 * p["q2"] / y[2] ** 6) / GRAVITY
            values = (1.0, y[0], y[2], y[1], y[3], y[4], 4 / 3 * rest * (region == 1), 2 * rest * (region == 2))
        for name, value in zip(names, values):
            out[name][here] = value
    out["ricci"] = 3 * LAMBDA + GRAVITY * (out["dust"] / 2 + out["strings"])
    return out


def _at(b: float, q2: float, mouth: float) -> np.ndarray:
    """The hole with the neck radius ``b`` where R = ``mouth``"""
    def reached(l, y, q2):
        return y[4] - mouth

    reached.terminal = True
    l0, y0 = _tip(b, q2)
    return solve_ivp(_hole, (l0, 5), y0, args=(q2,), events=reached, **RATE).y[:, -1]


def barriers(p: Dict, points: int = 60) -> List[Tuple[float, float]]:
    """The wider necks that are static with the same flux, mouth and circle: their radius over b, and energy above p."""
    b, q2, mouth = p["b"], p["q2"], p["mouth"]

    def misfit(other):
        return _at(other, q2, mouth)[2] - p["circle_at_mouth"]

    def energy(other):                                  # of the hole, with N = 1 at the mouth
        _, _, W, dW, R, dR, _ = _at(other, q2, mouth)
        return -(3 * R ** 2 * dR * W + R ** 3 * dW) / (GRAVITY * p["circle"])

    tries = np.linspace(b * 1.0005, mouth * 0.995, points)
    values = [misfit(t) for t in tries]
    roots = [brentq(misfit, *tries[i:i + 2], xtol=1e-13) for i in range(points - 1) if values[i] * values[i + 1] < 0]
    return [(root / b, energy(root) - energy(b)) for root in roots]


def least_flux(b: float, low: float = 0.15, high: float = 0.35) -> float:
    """Below this Q the radius is unstable. There a wider neck with the same flux has a smaller circle at the mouth."""
    def slope(flux):
        p, h = static_neck(b, flux), 1e-4 * b
        return _at(b + h, p["q2"], p["mouth"])[2] - _at(b - h, p["q2"], p["mouth"])[2]

    return brentq(slope, low, high, xtol=1e-6)
