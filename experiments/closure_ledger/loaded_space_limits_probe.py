"""Exploratory runs about docs/loaded_space.md. Nothing here was registered.

1. The cases behind the rule of the second protocol, which compares what the vibrations of a space can take from the
   packet with what the space tolerates. For the spaces of the two registered runs only the numbers are calculated
   here, because their archives have the rest.
2. Why does a space survive that a vibration takes much more than the tolerance? ``rise`` compares the state at rest
   with the other one, which is the rim. It says how much more the frequency of the strongest vibration grows on the
   way there than that of the two swings that drive it. At rest the vibration gains as much energy as the packet
   loses. Only this difference can carry the space over the rim. ``lift`` is the largest part of the way for which it
   suffices, so a space with less than 1 should keep its packet.
3. Where does the action of the packet go on the space E, which loses it?
4. Which field has less energy, so that the total stays zero with a packet inside?
5. The registered packets give half of their action to each of their two swings. What do the same two fluxes hold if
   the swings share the action differently?
6. The first scan of shapes finds a slow round pair on D and E that the protocol did not expect. Is it only a change
   of the potential of the three-form, which changes no field?
7. What is behind the two spaces that are in danger after 100 exchange times (loaded_space_long_probe.py)? F loses both
   packets after about 180 and 200, and one of its vibrations is close to a resonance. What does this vibration take?
   Does F keep the packets if the wave has another mass, so that the resonance is further away? On D both slow swings
   grow. Their frequencies have nearly the ratio 2:1. Do they also grow with a packet of another size, which changes
   this ratio? And does D lose its packets in the end?

It takes about 25 minutes on four cores.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_limits_probe
"""

from __future__ import annotations

import json
import math
import os
import re
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
from scipy.linalg import eigh

from experiments.closure_ledger import loaded_space_probe as first, loaded_space_vibrations_probe as second
from experiments.closure_ledger.loaded_space_long_probe import PHASES, both
from geometrodynamics.bulk import closed_shapes
from geometrodynamics.waves.loaded_space import K, Loaded, Stepper

SPLITS = (0.0, 0.25, 0.5, 0.75, 1.0)
# space, mass of the wave, action J0 in units of b^3, exchange times, grid (0 is the coarser one)
LATER = [("D", 1.5, 0.106, 600, 1), ("D", 1.5, 0.106, 600, 0), ("D", 1.5, 0.085, 300, 0), ("D", 1.5, 0.120, 300, 0),
         ("F", 1.45, 0.127, 300, 0), ("F", 1.47, 0.127, 300, 0), ("F", 1.49, 0.127, 300, 0), ("F", 1.52, 0.127, 300, 0)]
# b, q^2 / b^4, mass of the vortex field times b, share of the second flux, mass of the wave, action J0 in units of b^3
CASES = [(0.15, 0.77, 3.0, 0.4298, 1.3, 0.1546), (0.15, 0.77, 3.0, 0.4298, 1.4, 0.1441),
         (0.15, 0.77, 3.0, 0.4298, 1.45, 0.1393), (0.15, 0.77, 3.0, 0.4298, 1.55, 0.1306),
         (0.15, 0.77, 3.0, 0.4298, 1.6, 0.1266), (0.15, 0.77, 3.0, 0.4298, 1.7, 0.1192),
         (0.15, 0.77, 3.0, 0.4298, 1.8, 0.1126), (0.15, 0.77, 3.0, 0.38, 1.5, 0.0035),
         (0.15, 0.77, 3.0, 0.41, 1.5, 0.0682), (0.13, 0.80, 3.0, 0.38, 1.5, 0.1303),
         (0.18, 0.77, 3.0, 0.42, 1.5, 0.0773), (0.12, 0.80, 3.0, 0.37, 1.5, 0.1003),
         (0.073, 0.77, 3.0, 0.4046, 1.5, 0.1216), (0.20, 0.77, 3.0, 0.42, 1.5, 0.0724),
         (0.16, 0.77, 3.0, 0.40, 1.5, 0.0437), (0.10, 0.86, 3.0, 0.28, 1.5, 0.0963),
         (0.11, 0.77, 3.0, 0.42, 1.5, 0.1246), (0.05, 0.77, 3.0, 0.42, 1.5, 0.2),
         (0.045, 0.77, 3.0, 0.40, 1.5, 0.1673), (0.10, 0.80, 3.0, 0.3862, 1.5, 0.2),
         (0.10, 0.70, 3.0, 0.5308, 1.5, 0.1), (0.10, 0.85, 3.0, 0.2895, 1.5, 0.1),
         (0.10, 0.80, 3.0, 0.3668, 1.5, 0.1)]


class Watched(Loaded):
    """Keeps the last static state. After ``rim`` this is the second state at rest"""

    def settle(self, *arguments):
        self.last = super().settle(*arguments)
        return self.last


def round_changes(m: Loaded, y: np.ndarray) -> tuple:
    """Frequencies and shapes of the round changes around the fields y at rest. The packet's own answer is left out"""
    size = 6 * m.n
    push = np.concatenate([np.eye(size).reshape(6, m.n, size), np.zeros((2, m.n, size))])
    values, shapes = np.linalg.eig(
        m.wide().rhs(y[..., None] + 1e-25j * push, np.zeros_like(push))[:6].imag.reshape(size, size) / 1e-25)
    return np.sqrt(-values.astype(complex)), shapes


def rule(p: dict, load: float) -> dict:
    """The numbers of the rule, from the calculation at rest, and which vibration takes most"""
    m = Watched(p, 56).rest(load * p["b"] ** 3)
    speed, part = m.vibrations()
    i, j = np.unravel_index(np.argmax(part), part.shape)
    takes, tolerance = float(part.sum()), m.rim()[1] / load
    fields, modes = m.last[2:4]
    here, there = ([2 * w[0], w[0] + w[1], 2 * w[1]][j] for w in (m.packet.tone[:2], modes.tone[:2]))
    speeds, shapes = round_changes(m, m.still)
    k = np.argmin(abs(speeds - speed[i]))
    others, theirs = round_changes(m, fields)
    alike = abs(theirs.T @ shapes[:, k]) / np.linalg.norm(theirs, axis=0) / np.linalg.norm(shapes[:, k])
    best = np.argmax(np.where((abs(others.imag) < 1e-6) & (abs(others / speeds[k] - 1) < 0.15), alike, 0))
    rise = math.log(others[best].real / speeds[k].real) - math.log(there / here)
    return {"takes": takes, "tolerance": tolerance, "ratio": min(takes, 1.0) / tolerance, "rise": rise,
            "lift": min(takes, 1.0) * rise / tolerance, "alike": float(alike[best]),
            "strongest": [float(speed[i]), float(here)],
            "mismatch": [(m.matched(a) / p["b"] ** 3 / load - 1) / tolerance for a in PHASES]}


def known(test: str, name: str) -> dict:
    """The numbers of the rule for a space of one of the registered tests"""
    if test == "first":
        return rule(first.space(name), first.REST[name][2])
    with second.wave(second.SPACES[name][4]):
        return rule(second.space(name), second.REST[name][2])


def case(*numbers, periods: int = first.LONG, grid: int = 0) -> dict:
    """The numbers of the rule, and the two matched packets for 100 exchange times on one grid"""
    *place, load = numbers
    name = " ".join(map(str, place))
    second.SPACES[name] = tuple(place)
    n, dt = second.grids(name)[grid]
    with second.wave(place[4]):
        p = second.space(name)
        out, m = rule(p, load), Loaded(p, n).rest(load * p["b"] ** 3)
        return {**out, "points": n, "step": dt, **both(m, periods, dt)}


def later(name: str, mass: float, load: float, periods: int, grid: int) -> dict:
    """A space of the first test for a longer time, some with another mass of the wave or another packet"""
    return case(*first.SPACES[name], mass, load, periods=periods, grid=grid)


class Meter:
    """Reads the actions of the packet's two swings and of one vibration, in units of the packet's action at rest"""

    def __init__(self, m: Loaded):
        self.m, modes, still, w = m, m.packet, m.still, m.integral / m.circle
        T = modes.basis(m.nodes)
        self.waves = T @ modes.normal[:modes.n, :2], T @ modes.normal[modes.n:, :2]
        self.weights = w, w / (m.m2 * m.R ** 6)
        self.norm = np.sqrt(sum((a * np.exp(still[1] + c * still[2])) @ f ** 2
                                for a, c, f in zip(self.weights, (3, -3), self.waves)))
        speed, part = m.vibrations()
        self.speed, self.part = speed[np.argmax(part.sum(1))], part.sum(1).max()
        values, vectors = np.linalg.eig(m.matrix[:6 * m.n, :6 * m.n])
        i, zero = np.argmin(np.abs(np.sqrt(-values.astype(complex)) - self.speed)), np.zeros_like(still)
        self.look = np.linalg.inv(vectors)[i].real
        shape = np.concatenate([vectors[:, i].real.reshape(6, -1), zero[:2]])
        self.unit = m._support_energies(zero, shape)[0] * self.speed / (2 * K * m.circle) / m.load

    def __call__(self, y, v) -> list:
        """The two swings of the packet, the detector, and the two coordinates of the vibration"""
        m, w = self.m, self.m.packet.tone[:2]
        x = sum((a * np.exp(m.still[1] + c * m.still[2]) * u) @ f
                for a, c, f, u in zip(self.weights, (3, -3), self.waves, y[6:])) / self.norm
        p = sum((a * np.exp(y[1] + c * y[2]) * u) @ f
                for a, c, f, u in zip(self.weights, (3, -3), self.waves, v[6:])) / self.norm
        return [*(w * x ** 2 + p ** 2 / w) / 2 / m.load, m.share(y, v),
                self.look @ (y[:6] - m.still[:6]).ravel(), self.look @ v[:6].ravel() / self.speed]


def trace(name: str, periods: int) -> dict:
    """Where the action is, ten times in each exchange time: both swings of the packet, the detector, and what the
    vibration has taken, twice its own action. I read the vibration in a window of one exchange time, because the
    geometry also follows the packet slowly"""
    m = Loaded(first.space(name), 40).rest(first.REST[name][2] * first.SPACES[name][0] ** 3)
    read, size = Meter(m), math.ceil(m.packet.time / 2)
    per = 10 * size
    y, v = [x[..., None] for x in m.solve(m.matched(), 0.0)[:2]]
    s, rows, circle = Stepper(m, m.packet.time / per), [read(y[..., 0], v[..., 0])], [0.0]
    for _ in range(periods * per):
        y, v, good = s.step(y, v)
        if not good.all() or abs(m.eq[1] @ y[1, :, 0]) > first.LOST:
            break
        circle.append(float(m.eq[1] @ y[1, :, 0]))
        rows.append(read(y[..., 0], v[..., 0]))
    *swings, detector, c, d = np.array(rows).T
    turning = (c + 1j * d) * np.exp(1j * read.speed * m.packet.time / per * np.arange(len(c)))
    window = np.hanning(per + 1)
    taken = 2 * read.unit * np.abs(np.convolve(turning, window / window.sum(), "valid")) ** 2
    return {"vibration": float(read.speed), "takes": float(read.part), "circle": np.round(circle[::size], 5).tolist(),
            **{key: np.round(x[::size], 5).tolist() for key, x in zip(("first", "second", "detector"),
                                                                      (*swings, detector))},
            "vibration_from_0.5_T": np.round(taken[::size], 5).tolist()}


def paid(name: str) -> dict:
    """The energy that each magnetic field loses when the packet moves in, in units of the packet's energy.

    If the two fluxes stay as they are without a packet, a slow swing of the space has to pay. ``swing`` is how far
    ln(circle) would go in it, for the spaces that are at rest when they are empty."""
    m, load, out = Loaded(first.space(name), 48), first.REST[name][2] * first.SPACES[name][0] ** 3, {}
    if name not in first.OPEN:
        rate = m.rest(0.0).launch(load)[1]
        out["swing"] = abs(float(m.eq[1] @ rate[1])) / m.slow[0].real
    m.rest(load)
    (a, b), (h, B, _) = m.fluxes, m.empty
    lost = -m.integral @ np.stack([m.N ** 2 * h * a * (2 + a), B ** 2 * b * (2 + b)], 1) / 2
    energy = m.stress(m.still, m.packet, *(np.diag(m.load / 2 * m.packet.tone[:2] ** power) for power in (-1, 1)))[1]
    return dict(out, **dict(zip(("three-form", "Maxwell field"), (-lost / (m.integral @ energy)).tolist())))


class Split(Loaded):
    """A packet whose faster swing does not have half of the action"""

    part = 0.5                                                        # of the action, in the slower one of the two

    def both(self, J):
        return 2 * J * np.array([self.part, 1 - self.part])

    def with_the_same_fluxes(self, part: float):
        """Go to the state at rest with another split, at the two fluxes of the packet with equal parts"""
        (x, z), scale = self.start, np.array([1, 1, self.load])
        self.part, u = part, np.array([*x[:2], self.load]) / scale

        def left(u):
            return self.settle(np.r_[(u * scale)[:2], x[2:]], z, self.both(u[2] * self.load))
        for _ in range(12):
            slope = np.stack([left(u + e)[0][:3] - left(u - e)[0][:3] for e in 1e-6 * np.eye(3)], 1) / 2e-6
            move = np.linalg.solve(slope, -left(u)[0][:3])
            u = u + move
            if np.abs(move).max() < 1e-9:
                break
        else:
            raise ValueError("no space at rest found")
        _, _, self.still, self.packet, _ = left(u)
        self.load = u[2] * self.load
        return self


def split(name: str) -> list:
    """What the same two fluxes hold for other splits: the action in b^3, the packet's energy, and the circle"""
    cube, out = first.SPACES[name][0] ** 3, []
    for part in SPLITS:
        m = Split(first.space(name), 48).rest(first.REST[name][2] * cube).with_the_same_fluxes(part)
        J = np.array([part, 1 - part]) * m.load / cube
        out.append({"part": part, "action": float(J.sum()), "energy": float(J @ m.packet.tone[:2]),
                    "circle": float(m.eq[1] @ m.still[1])})
    return out


def potential(name: str) -> dict:
    """The slowest round change B = d(f d theta) of the three-form's potential, with H = dB = 0, for two grids.

    It has an equation of its own, (N R^3 f' / W)' = lambda R^3 f / (N W). ``scan`` holds the two nearest values that
    the scan of shapes finds with each of its two gauge conditions, before it compares them."""
    p = first.shape(name)
    b, top = p["b"], math.asinh(p["end"] / p["b"])
    values = []
    for n in (30, 40):
        x, w = np.polynomial.legendre.leggauss(4 * n)
        t, w, cheb = top * (x + 1) / 2, w * top / 2, np.polynomial.chebyshev
        there, jac, u = p["fields"](b * np.sinh(t)), b * np.cosh(t), 2 * (t / top) ** 2 - 1
        N, W, R = (there[key] for key in "NWR")
        T = cheb.chebval(u, np.eye(n)).T
        slope = cheb.chebval(u, cheb.chebder(np.eye(n), axis=0)).T * (4 * t / top ** 2)[:, None]
        f, df = (t / top)[:, None] ** 2 * T, 2 * (t / top ** 2)[:, None] * T + (t / top)[:, None] ** 2 * slope
        stiff, mass = (df.T * (w * N * R ** 3 / (W * jac))) @ df, (f.T * (w * R ** 3 * jac / (N * W))) @ f
        values.append(-float(eigh(stiff, mass, eigvals_only=True)[0]))
    scan = {}
    for gauge, points in ((1.0, 40), (3.0, 50)):
        z = np.concatenate([closed_shapes.modes(part, p, 0, 1, gauge=gauge, points=points)
                            for part in closed_shapes.sector(0, 0, 2, True)])
        scan[str(gauge)] = [first.pair(x) for x in z[np.argsort(abs(z - values[1]))[:2]]]
    return {"alone": values, "scan": scan}


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    """The longest ones come first"""
    work = {("later", *map(str, x)): ("later", x) for x in LATER}
    work.update({("case", *map(str, x)): ("case", x) for x in sorted(CASES)})
    work.update({("trace", name): ("trace", (name, periods)) for name, periods in (("E", 10), ("F", 30))})
    for test, probe in (("first", first), ("second", second)):
        work.update({("known", test, name): ("known", (test, name)) for name in probe.SPACES})
    work.update({(kind, name): (kind, (name,)) for name in first.SPACES for kind in ("paid", "split")})
    work.update({("potential", name): ("potential", (name,)) for name in first.NEW})
    return work


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values())))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "report": "docs/loaded_space.md",
            "verdict_class": "EXPLORATORY_RUNS_WITHOUT_A_VERDICT",
            "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    folder = first.HERE / "runs" / (now + "_loaded_space_limits_probe")
    folder.mkdir(parents=True)
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))      # short lists
    (folder / "probe.json").write_text(text + "\n")
    for name, x in result["done"].items():
        if not name.startswith("trace"):
            print(name, x)
    print(result["verdict_class"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
