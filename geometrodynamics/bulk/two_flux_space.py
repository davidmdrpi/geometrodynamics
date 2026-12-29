"""A closed space with two necks that are held open by two magnetic fluxes. No dust, no strings and no edge.

Protocol: docs/second_flux_prereg.md. Results: docs/second_flux.md.

Space has a sphere S^3 of radius R, a circle of radius W, and the proper distance l from the first neck:

    ds^2 = -N^2 dt^2 + dl^2 + W^2 dtheta^2 + R^2 dOmega_3^2,   0 <= theta < 2 pi.

At both ends the circle has shrunk to a point, as around the centre of a plane. There R has its smallest value b. In
the middle, at the equator, R = 1. This is the unit of length, and N = 1 there. All of it follows from one action, with
Einstein's term, one cosmological constant and three fields. kappa is contained in the fields, and they add to R^a_a

- the three-form with the flux q through every S^3: ``-2 q^2 / R^6`` for t, l, theta and ``2 q^2 / R^6`` for the sphere,
- the second flux, a Maxwell field B = P / (N R^3) through the surface of l and theta: ``3 B^2 / 4`` for l and theta,
  and ``-B^2 / 4`` for t and the sphere,
- a field n with five components and n^2 = 1 that points along the direction Omega on the sphere, and near the necks
  is tilted towards a pole of its target S^4, n = (cos chi(l), sin chi(l) Omega): ``F chi'^2`` for l, and
  ``F sin(chi)^2 / R^2`` for the sphere. It does not reach the poles, because chi > 0 on the first neck,

and Lambda / 2 for every direction. ``flux`` is Q = q^2 / b^4, ``second`` is P^2 / b^4 with N = 1 on the neck, and
``wound`` is F, the strength kappa f^2 of the field n.

For small necks only two things move slowly: the radius a of the volume and the radius L of the circle there. Far away
from a neck N = 1 - A / R^2 and W = L (1 - C / R^2). The two necks then add ``mu(L) = L (9 A + 3 C)`` to the energy, at
fixed fluxes, and the slow motion follows from

    -12 a^2 a'^2 L - 8 a^3 a' L' + 4 (3 - F) a^2 L - 2 Lambda a^4 L - mu(L).

At rest A = C and Lambda = 6 C. ``two_numbers`` gives Lambda and the firmness m = L mu''(L) of the circle.
"""

from __future__ import annotations

import functools
import math
from typing import Dict, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, root

RATE = dict(method="DOP853", rtol=1e-11, atol=1e-14)
START, FAR = 1e-5, 400.0                                    # both in units of b


def _slopes(l, y, q2, p2, pull, wound):
    """y = (ln N, slope, W, slope, R, slope, chi, slope), with N = 1 on the neck. ``pull`` is Lambda / 2."""
    n, dn, W, dW, R, dR, chi, dchi = y
    three, two = 2 * q2 / R ** 6, p2 * np.exp(-2 * n) / R ** 6 / 4
    sphere = pull + three - two + wound * np.sin(chi) ** 2 / R ** 2
    return [dn, -dn * (dn + dW / W + 3 * dR / R) - (pull - three - two),
            dW, -W * (pull - three + 3 * two) - dW * (dn + 3 * dR / R),
            dR, R * (2 / R ** 2 - sphere) - dR * (dn + dW / W + 2 * dR / R),
            dchi, 3 * np.sin(chi) * np.cos(chi) / R ** 2 - dchi * (dn + dW / W + 3 * dR / R)]


def _tip(b, q2, p2, pull, wound, chi):
    """Series around the neck"""
    l, three, two = START * b, 2 * q2 / b ** 6, p2 / b ** 6 / 4
    n = -(pull - three - two) / 2
    r = (2 / b ** 2 - pull - three + two - wound * math.sin(chi) ** 2 / b ** 2) / 2
    c = 1.5 * math.sin(chi) * math.cos(chi) / b ** 2
    w = -(pull - three + 3 * two) - n - 3 * r
    return l, [n * l * l / 2, n * l, l + w * l ** 3 / 6, 1 + w * l * l / 2, b + b * r * l * l / 2, b * r * l,
               chi + c * l * l / 2, c * l]


def flat_neck(flux: float, second: float) -> Dict:
    """One neck with b = 1 in flat space, without Lambda and without the field n. N = 1 far away."""
    l0, y0 = _tip(1.0, flux, second, 0.0, 0.0, 0.0)
    s = solve_ivp(_slopes, (l0, FAR), y0, args=(flux, second, 0.0, 0.0), dense_output=True, **RATE)
    n, dn, W, dW, R, _, _, _ = s.y[:, -1]
    A, C = R ** 3 * dn / 2, R ** 3 * dW / W / 2
    edges = np.concatenate([np.linspace(START, 6, 40), np.geomspace(6, FAR, 30)[1:]])
    x, w = np.polynomial.legendre.leggauss(12)
    l = ((edges[:-1] + edges[1:]) / 2)[:, None] + (np.diff(edges) / 2)[:, None] * x
    y = s.sol(l.ravel())
    through = math.sqrt(second) * (np.sum((np.diff(edges) / 2)[:, None] * w * (
        y[2] * np.exp(-y[0]) / y[4] ** 3).reshape(l.shape)) + W * math.exp(-n) / (2 * R * R))
    return dict(circle=W * (1 + C / R ** 2), lapse=math.exp(-n) / (1 + A / R ** 2), through=through, A=A, C=C, far=s)


@functools.lru_cache(None)
def at_rest(flux: float) -> float:
    """The second flux P^2 / b^4 for which one neck pulls on volume and circle just as a closed space at rest needs"""
    def excess(second):
        neck = flat_neck(flux, second)
        return neck["A"] - neck["C"]

    return brentq(excess, 0.3, 6.0, xtol=1e-10)


def two_numbers(flux: float, part: float = 1.0) -> Dict[str, float]:
    """Lambda and the firmness m of the circle, both over b^2, from one neck in flat space.

    ``part`` is the share of the second flux of a space at rest. For ``part < 1`` light that runs around the circle has
    to supply the rest. Its energy is ~ 1 / L, and ``light`` is what it adds to m. ``mass_check`` compares d mu / dL
    with the pull on the circle, and must be 1.
    """
    second, step = part * at_rest(flux), 1e-4
    here = flat_neck(flux, second)
    names = ("circle", "through", "A", "C")

    def slope(high, low):
        return {name: (high[name] - low[name]) / (2 * step) for name in names}

    by_flux = slope(flat_neck(flux + step, second), flat_neck(flux - step, second))
    by_second, both = dict.fromkeys(names, 0.0), [0, 0, 1]
    # ln of the circle, of the second flux and of q change with ln b by 1, 1 and 2. Both fluxes stay, ln L grows by 1.
    if part > 0:
        by_second = slope(flat_neck(flux, second + step), flat_neck(flux, second - step))
        both = [1, by_flux["through"] / here["through"], by_second["through"] / here["through"]]
    rows = [[1, by_flux["circle"] / here["circle"], by_second["circle"] / here["circle"]], both, [2, 1 / (2 * flux), 0]]
    radius, d_flux, d_second = np.linalg.solve(rows, [1, 0, 0])
    A, C = here["A"], here["C"]
    dA, dC = (2 * here[x] * radius + by_flux[x] * d_flux + by_second[x] * d_second for x in ("A", "C"))
    return dict(second=second, circle=here["circle"], lapse=here["lapse"], Lambda=3 * (A + C), neck=3 * dA + 9 * dC,
                light=6 * (C - A), firmness=3 * dA + 9 * dC + 6 * (C - A), radius_per_circle=float(radius),
                mass_check=(9 * A + 3 * C + 9 * dA + 3 * dC) / (3 * A + 9 * C))


def slow_motion(Lambda: float, firmness: float) -> Tuple[np.ndarray, np.ndarray]:
    """Squared rates of the two slow changes, the one that grows fastest first, and d ln L / d ln a in each of them

    Not for ``firmness = 0``, near Q = 0.533. Both rates vanish there, and smaller terms that are left out here decide.
    """
    rates = np.roots([1, 3 * firmness / 8, -firmness * Lambda / 4])
    rates = rates[np.argsort(-rates.real)]
    return rates, 8 * rates / firmness


def with_matter(one: Dict[str, float], volume: float, circle: float) -> Dict:
    """The slow changes, if other matter takes the place of the light in ``two_numbers`` with ``part < 1``.

    It is spread evenly over the volume, and its energy goes as a^volume L^circle. Light around the circle has 0 and -1.
    A field that is wound around the circle, and has the same strength everywhere, has 4 and -1.
    """
    missing = one["light"]                                   # 6 (C - A), which the space at rest needs
    energy, pull = missing / (1 - circle), 2 * one["Lambda"] + missing / 2                   # pull is 3 A + 9 C
    Lambda = (pull + circle * energy - volume * energy / 2) / 2
    firmness, mixed = one["neck"] + circle * (circle - 1) * energy, volume * missing
    rates = np.roots([64, 16 * mixed + 24 * firmness,
                      mixed ** 2 - firmness * (16 * Lambda - volume * (2 - volume) * energy)])
    return dict(rates=rates[np.argsort(-rates.real)], energy=energy, Lambda=Lambda, firmness=firmness)


def with_vortex(one: Dict[str, float], mass: float) -> Dict:
    """The slow changes, if a field of the mass ``mass`` / b takes the place of the light. Its phase runs around the circle.

    It has the same strength everywhere, apart from the necks, and in a longer circle it is stronger. So its energy goes
    as a^4 (1 / L - x / L^3) with ``x`` = 1 / (mass times the radius of the circle)^2. ``wound`` is (3 - F) / b^2, and
    ``strength`` is that of a field without winding, over b^2.
    """
    x = 1 / (mass * one["circle"]) ** 2
    scale = one["light"] / (2 - 4 * x)
    energy, pull, firmness = scale * (1 - x), scale * (3 * x - 1), one["neck"] + scale * (2 - 12 * x)
    Lambda = one["Lambda"] + one["light"] / 4 + pull / 2 - energy
    rates = np.roots([64, 24 * firmness + 64 * one["light"],
                      16 * one["light"] ** 2 - firmness * (16 * Lambda + 8 * energy)])
    return dict(rates=rates[np.argsort(-rates.real)], Lambda=Lambda, wound=Lambda + energy / 2, x=x,
                strength=math.sqrt(scale) * one["circle"])


def vortex_window(flux: float, mass: float) -> Tuple[float, float]:
    """The shares of the second flux between which neither slow change grows, with such a field on one flat neck"""
    def slow(part):
        rates = with_vortex(two_numbers(flux, part), mass)["rates"]
        return (rates[0] * rates[1]).real, ((rates[0] - rates[1]) ** 2).real

    parts = np.arange(0.95, 0.12, -0.03)                     # above the window the product is negative. Below it the
    values = np.array([slow(part) for part in parts])        # two are a pair, and the square of the difference is.
    high = int(np.argmax(values[:, 0] > 0))
    top = brentq(lambda part: slow(part)[0], parts[high], parts[high - 1], xtol=1e-7)
    low = int(np.argmax((parts < top) & (values[:, 1] < 0)))
    return brentq(lambda part: slow(part)[1], parts[low], min(parts[low - 1], top), xtol=1e-7), top


def between_necks(flux: float, part: float = 1.0) -> Dict[str, float]:
    """lambda = q^2 over b^2 for the two slow changes that BAM's rule forbids, from one neck in flat space.

    ``shift``: the second flux moves from one neck to the other. The neck that gets more of it changes its size, and the
    circle far away stays. A neck with the flux Phi in it has the energy M, with dM / dPhi = 2 P. Together the two have
    the energy M'' dPhi^2, and the moving flux has 4 (d dPhi / dt)^2 / 3 L. So lambda = -3 L M'' / 4 = -3 L P' / 2.

    ``fall``: the necks leave their opposite places and fall towards each other, like two bodies on the unit S^4 with
    the mass M = (6 A + 2 C) L. The pull of one falls to zero at the opposite place, and is 3/16 of its strength there
    per distance. Four things pull: clocks (A), the circle (C, times d ln M / d ln L), the three-form that runs from one
    neck to the other, and the second flux. The last one pushes them apart, because in the space without the circle its
    potential is a scalar.
    """
    second, step = part * at_rest(flux), 1e-4
    here = flat_neck(flux, second)
    logs = {name: math.log(value) for name, value in here.items() if name in ("circle", "through", "lapse")}

    def slope(high, low):
        return {name: (math.log(high[name]) - math.log(low[name])) / (2 * step) for name in logs}

    by_flux = slope(flat_neck(flux + step, second), flat_neck(flux - step, second))
    by_second = slope(flat_neck(flux, second + step), flat_neck(flux, second - step))
    rows = [[1, by_flux["circle"], by_second["circle"]], [2, 1 / (2 * flux), 0],              # L and q stay, and
            [1, by_flux["through"], by_second["through"]]]                                    # ln Phi grows by 1
    radius, d_flux, d_second = np.linalg.solve(rows, [0, 0, 1])
    charge = math.sqrt(second) * here["lapse"]                                                # P with N = 1 far away
    d_charge = 2 * radius + d_second / (2 * second) + by_flux["lapse"] * d_flux + by_second["lapse"] * d_second
    A, C = here["A"], here["C"]
    pulls = [3 * A / 4, 3 * C / 4 * (3 * A + 9 * C) / (9 * A + 3 * C), 3 * flux / (6 * A + 2 * C),
             -3 * charge ** 2 / 4 / (6 * A + 2 * C)]
    return dict(shift=-1.5 * here["circle"] * charge / here["through"] * d_charge, fall=sum(pulls), pulls=pulls)


def wave_around(x: float, m: int = 1) -> float:
    """lambda = q^2 of the softest wave with m periods around a long tube of radius 1, with ``x`` as in ``with_vortex``

    The wave makes the phase run faster on one side and slower on the other. For m = 1 it grows if x > 1 / 5, that is if
    the mass times the radius is below the square root of 5.
    """
    square = 1 / (2 * x) - 1
    return math.sqrt(4 * m * m + square ** 2) - m * m - square


def same_fluxes(flux: float, way: int, count: int = 60, step: float = 0.03) -> Dict[str, np.ndarray]:
    """Necks at rest in flat space that have the two fluxes of a closed space at rest, but other sizes of the circle.

    Follows the line of constant fluxes in the plane of Q and P^2 / b^4, first towards larger (``way`` = 1) or smaller
    circles. Circle and radius are relative to the first neck. ``pull`` = 3 A + 9 C and ``mass`` = 9 A + 3 C, the energy
    of both necks per length of the circle, are over its b^2.
    """
    unit = np.array([1.0, 4.0])                              # of the two coordinates

    def level(x):
        neck = flat_neck(*x)
        return math.log(neck["through"] / x[0] ** 0.25), neck

    def slope(x, of):
        return np.array([(of(x + h) - of(x - h)) / 2e-5 for h in 1e-5 * np.diag(unit)])

    x, before, rows = np.array([flux, at_rest(flux)]), None, []
    target, first = level(x)
    for _ in range(count):
        _, neck = level(x)
        b = (flux / x[0]) ** 0.25
        rows.append((b * neck["circle"] / first["circle"], b, b * b * (3 * neck["A"] + 9 * neck["C"]),
                     b * b * (9 * neck["A"] + 3 * neck["C"]), neck["lapse"], *x))
        across = slope(x, lambda y: level(y)[0])
        along = np.array([-across[1], across[0]]) / np.hypot(*across)
        if before is None:
            before = way * slope(x, lambda y: math.log(level(y)[1]["circle"] / y[0] ** 0.25))
        along = along * np.sign(along @ before)
        x, before = x + step * along * unit, along
        if x[1] < 0.1 or not 0.1 < x[0] < 0.97 + x[1] / 8:   # no second flux, or no neck
            break
        for _ in range(8):                                   # back to the line
            miss, across = level(x)[0] - target, slope(x, lambda y: level(y)[0])
            x = x - miss * across / (across @ across) * unit
            if abs(miss) < 1e-11:
                break
    return dict(zip(("circle", "radius", "pull", "mass", "lapse", "flux", "second"), np.array(rows).T))


def large_motion(flux: float, change: float, largest: float = 20.0) -> Dict:
    """Volume and circle after a small push, for small necks that follow at once with the same two fluxes.

    It starts with the change that grows, and the circle is longer by the part ``change``. Times are in units of 1 / b,
    a and L relative to the space at rest. Ends when the circle is ``largest`` or has its smallest size.
    """
    necks = same_fluxes(flux, 1 if change > 0 else -1)
    wrong = np.diff(necks["circle"]) * np.sign(change) <= 0
    count = int(np.argmax(wrong)) + 1 if wrong.any() else len(necks["circle"])
    order = np.argsort(necks["circle"][:count])
    L, pull = necks["circle"][:count][order], necks["pull"][:count][order]
    curve = CubicSpline(L, pull)
    total = curve.antiderivative()                           # by the first law this is the energy of the necks
    Lambda, one = pull[L == 1][0] / 2, two_numbers(flux)
    rates, circles = slow_motion(Lambda, one["firmness"])

    def energy(c):                                           # beyond the last neck the pull hardly changes
        near = np.clip(c, L[0], L[-1])
        return necks["mass"][0] + total(near) - total(1) + (c - near) * curve(near)

    def constraint(y):
        a, da, c, dc = y
        terms = [12 * a ** 2 * da ** 2 * c, 8 * a ** 3 * da * dc, 4 * Lambda * a ** 2 * c, -2 * Lambda * a ** 4 * c,
                 -energy(c)]
        return sum(terms), sum(map(np.abs, terms))

    def motion(_, y):
        a, da, c, dc = y
        now = curve(np.clip(c, L[0], L[-1]))
        dda = -(12 * a ** 2 * da ** 2 + 2 * Lambda * a ** 2 * (2 - a ** 2) - now) / (8 * a ** 3)
        push = -24 * a * da ** 2 * c - 24 * a ** 2 * da * dc + 8 * Lambda * a * c * (1 - a ** 2)
        ddc = -(push + 48 * a * da ** 2 * c + 24 * a ** 2 * dda * c + 48 * a ** 2 * da * dc) / (8 * a ** 3)
        return [da, dda, dc, ddc]

    def ends(_, y):
        return (y[2] - largest) if change > 0 else (y[2] - L[0])

    ends.terminal = True
    a, rate = change / circles[0].real, math.sqrt(rates[0].real)
    start = [1 + a, 0, 1 + change, rate * change]
    start[1] = brentq(lambda v: constraint([start[0], v, *start[2:]])[0], *sorted((0, 3 * rate * a)))
    s = solve_ivp(motion, (0, 200), start, events=ends, rtol=1e-10, atol=1e-12)
    left, size = constraint(s.y)
    return dict(folds=s.t * rate, rate=rate, volume=s.y[0], circle=s.y[2], constraint=float(np.abs(left / size).max()),
                necks=necks, count=count, smallest=float(L[0]) if wrong.any() else None,
                first_law=float(np.abs(energy(L) / L / necks["mass"][:count][order] - 1).max()))


def static_space(b: float, flux: float) -> Dict:
    """The space at rest with the neck radius ``b`` and the flux Q. Both halves are alike.

    Shoots from the neck, and finds the second flux, Lambda, the strength of n and its value on the neck so that N, W
    and chi are even or odd about the equator, where R = 1.
    """
    q2, second = flux * b ** 4, at_rest(flux)
    neck = flat_neck(flux, second)

    def small(l, y):                                       # sin(chi) far below 1, on the neck in flat space
        n, dn, W, dW, R, dR, _, _ = neck["far"].sol(l)
        return [y[1], 3 * y[0] / R ** 2 - y[1] * (dn + dW / W + 3 * dR / R)]

    growth = solve_ivp(small, (START, FAR), [1, 1.5 * START], rtol=1e-10, atol=1e-12).y[1, -1]

    def equator(l, y, *_):
        return y[5]

    equator.terminal, equator.direction = True, -1

    def shoot(u):
        numbers = (q2, u[0] * b ** 4, u[1] * b * b / 2, u[2])
        l0, y0 = _tip(b, *numbers, u[3] * b)
        return numbers, solve_ivp(_slopes, (l0, 4), y0, args=numbers, events=equator, dense_output=True, **RATE)

    def misfit(u):
        s = shoot(u)[1]
        if not len(s.t_events[0]):
            return np.full(4, 10.0)
        _, dn, W, dW, R, _, chi, _ = s.y[:, -1]
        return np.array([dn, dW / W, chi - math.pi / 2, R - 1]) / b ** 2

    found = root(misfit, [second, 6 * neck["C"], 3.0, 1 / growth], method="hybr", options=dict(xtol=1e-11))
    if np.abs(found.fun).max() > 1e-6:
        raise ValueError("no space at rest found for this neck")
    numbers, s = shoot(found.x)
    return dict(b=b, flux=flux, second=float(found.x[0]), Lambda=2 * numbers[2], wound=float(found.x[2]),
                chi=float(found.x[3] * b), end=float(s.t[-1]), circle=float(s.y[2, -1]), lapse=math.exp(-s.y[0, -1]),
                misfit=float(np.abs(found.fun).max()), numbers=numbers, solution=s.sol)


def fields(p: Dict, l: np.ndarray) -> Dict[str, np.ndarray]:
    """N, W, R and chi with two derivatives, the strengths of three-form (``H``) and second flux (``B``), constants"""
    if "fields" in p:
        return p["fields"](np.asarray(l, float))
    y = p["solution"](np.asarray(l, float))
    n, dn, W, dW, R, dR, chi, dchi = y
    _, ddn, _, ddW, _, ddR, _, ddchi = _slopes(l, y, *p["numbers"])
    N = np.exp(n) * p["lapse"]
    return dict(N=N, dN=N * dn, ddN=N * (ddn + dn ** 2), W=W, dW=dW, ddW=ddW, R=R, dR=dR, ddR=ddR, chi=chi, dchi=dchi,
                ddchi=ddchi, H=math.sqrt(8 * p["numbers"][0]) / R ** 3,
                B=math.sqrt(p["numbers"][1]) * np.exp(-n) / R ** 3, wound=p["wound"], Lambda=p["Lambda"])


def checks(p: Dict) -> Dict[str, float]:
    """How well the space at rest obeys the one equation that was not used, and a relation that follows from two others.

    The equation is that for R_ll, which has no second derivatives left after the trace is taken out. The relation is
    ``integral of N W R^3 (rho + p_theta) = N(0) b^3``, from the neck to the equator. Only the second flux adds to it.
    """
    x, w = np.polynomial.legendre.leggauss(40)
    edges = np.concatenate([[START * p["b"]], np.geomspace(0.2 * p["b"], p["end"], 12)])
    l = ((edges[:-1] + edges[1:]) / 2)[:, None] + (np.diff(edges) / 2)[:, None] * x
    f = fields(p, l.ravel())
    n, u, r = f["dN"] / f["N"], f["dW"] / f["W"], f["dR"] / f["R"]
    left = n * u + 3 * n * r + 3 * u * r + 3 * r * r - 3 / f["R"] ** 2
    right = (-f["Lambda"] - f["H"] ** 2 / 4 + f["B"] ** 2 / 2
             + f["wound"] * (f["dchi"] ** 2 - 3 * np.sin(f["chi"]) ** 2 / f["R"] ** 2) / 2)
    total = np.sum((np.diff(edges) / 2)[:, None] * w * (f["N"] * f["W"] * f["R"] ** 3 * f["B"] ** 2).reshape(l.shape))
    return dict(equation=float(np.abs(left - right).max() * p["b"] ** 2),
                relation=float(total / (p["lapse"] * p["b"] ** 3) - 1))


def product_space(sphere: float, circle: float) -> Dict:
    """The exact space R x S^2 x S^3 with two fluxes and Lambda, as a control. ``circle`` is the radius of S^2."""
    def everywhere(l):
        one, zero = np.ones_like(l), np.zeros_like(l)
        return dict(N=one, dN=zero, ddN=zero, W=circle * np.sin(l / circle), dW=np.cos(l / circle),
                    ddW=-np.sin(l / circle) / circle, R=sphere * one, dR=zero, ddR=zero, chi=zero, dchi=zero,
                    ddchi=zero, H=2 / sphere * one, B=one / circle, wound=0.0,
                    Lambda=2 / sphere ** 2 + 1 / (2 * circle ** 2))

    return dict(b=circle, end=circle * math.pi / 2, circle=circle, fields=everywhere)
