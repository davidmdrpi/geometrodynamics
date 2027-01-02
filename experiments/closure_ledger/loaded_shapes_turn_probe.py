"""Why the partner part rises slowly for k = 1, and what is left of it without the uniform turn (exploratory)

Written after the long runs of ``loaded_shapes_probe`` were done. There the partner part of the bumps with k = 1 rises
slowly on several spaces. This probe follows four of them for 300 exchange times and looks for the reason.

- **The turn.** A uniform turn of the field n costs nothing on any round space. So a push lets it drift on. The units of
  the registered test belong to the space at rest. While the space moves, the turn looks a little like slow vibrations
  in these units. ``Turn`` calculates this picture from the exact solution. ``clean`` takes it out.
- **The full factor.** The registered factor starts only with positive frequencies. A real change also has the
  conjugate part, and both can add up. ``full`` starts with both. It is at most the sum of the registered factor
  (``true``) and of the partner part.

- **What is left on K5.** Without the turn one part still rises on K5: a vibration that grows together with itself. It
  was found in the first run of this probe. "K5 again" follows it with other numbers. It measures the frequency of this
  vibration on the moving space and looks for twice this frequency in the round motion.

C has a smaller time step, because the round motion needs too many iterations there after 175 exchange times.

Run as ``python -m experiments.closure_ledger.loaded_shapes_turn_probe FOLDER``. It takes about four hours on four
cores. The folder keeps finished cases."""

from __future__ import annotations

import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from experiments.closure_ledger import loaded_shapes_probe as probe
from geometrodynamics.bulk.loaded_shapes import GAUSS, Moving, Net, Shapes, numbers, product
from geometrodynamics.waves import loaded_space

KIND, LONG = (1, 1, 0, -1), 300
# the largest partner parts for this kind in the long runs, and the case that was added later
CASES = {"B": {}, "K5": {}, "C": {"periods": 200, "step": .3}, "K4": {},
         "K5 again": {"periods": 200, "step": .3, "points": 60, "gauge": .5, "watch": 3.1404}}
PARTS = ("true", "partner", "full", "clean partner", "clean full", "overlap", "turn", "picture", "defect", "circle")


class Turn:
    """The uniform turn of n, an exact solution on a moving round space. One of its two parts follows the angle of n"""

    def __init__(self, net: Net, moving: Moving):
        m = net.model
        shape, n = (net.shapes.size, net.count), net.allowed.shape[1]
        functions = np.einsum("snk,skj->snj", net.f, net.allowed.reshape(*shape, n))
        self.net, self.damping, self.root = net, moving.damping, np.sqrt(m.integral)
        self.back = np.linalg.pinv((functions * self.root[None, :, None]).reshape(-1, n))
        self.parts = functions @ np.linalg.svd(moving.rest[3])[2][-1].conj()                  # at rest it costs nothing
        self.follows = np.argmax(np.ptp(np.abs(self.parts), axis=1))
        self.size = self.parts[self.follows, 0] / np.cos(m.chi[0])

    def __call__(self, y, v):
        m, now, speed = self.net.model, self.parts.copy(), np.zeros_like(self.parts)
        now[self.follows] = self.size * np.cos(m.chi + y[3])
        speed[self.follows] = -self.size * np.sin(m.chi + y[3]) * v[3]
        c, c_t = (self.back @ (x * self.root).ravel() for x in (now, speed))
        M, G, _, _ = self.net.matrices(numbers(m, y, v, self.damping))
        return np.concatenate([c, M @ c_t + G @ c])


def norm(x) -> float:
    return float(np.linalg.norm(x, 2))


def lines(states, dt: float, near: float, most: int = 6, pad: int = 8) -> list:
    """The strongest frequencies of the round motion close to ``near``, with their sizes"""
    y = states[0].reshape(-1, states[0].shape[-1])
    window = np.hanning(y.shape[1])
    size = np.linalg.norm(np.fft.rfft((y - y.mean(1)[:, None]) * window, pad * y.shape[1]), axis=0) * 2 / window.sum()
    size /= np.sqrt(len(y))
    omega = 2 * np.pi * np.fft.rfftfreq(pad * y.shape[1], dt)
    top = [i for i in np.flatnonzero(abs(omega - near) < .05) if size[i] > max(size[i - 1], size[i + 1])]
    return [[float(f"{omega[i]:.5f}"), float(f"{size[i]:.3g}")] for i in sorted(top, key=lambda i: -size[i])[:most]]


def push(name: str = "K5") -> dict:
    """Frequencies of the round motion alone: slow swings, ω₁ + ω₂, 2ω₂ and those close to twice 3.1437"""
    way = probe.way_of(name, probe.WAY)
    with probe.second.wave(probe.mass(name)):
        _, dt, _, states = probe.history(name, 0.0, LONG, way["points"], way["step"])
    return {key: lines([states[0][:, ::way["points"] // 3]], dt, near, pad=64) for key, near in (
        ("slow", .07), ("sum", 3.02), ("double", 3.2), ("push", 6.29))}


def watched(omega: float, time: float, own: list, partner: list, states, dt: float) -> dict:
    """The frequency that one vibration has on the moving space, and the part of it that comes with the opposite sign"""
    t = time * np.arange(1, len(own) + 1)
    moving = omega - np.polyfit(t, np.unwrap(np.angle(own * np.exp(1j * omega * t))), 1)[0]   # it swings as exp(-iωt)
    return {"at_rest": float(omega), "moving": float(f"{moving:.6f}"), "lines": lines(states, dt, 2 * moving),
            "partner": [float(f"{abs(x):.4g}") for x in partner],
            "angle": [float(f"{x:.4g}") for x in np.angle(partner * np.exp(-1j * moving * t))]}


def follow(name: str, periods: int = LONG, watch: float = 0.0, **way) -> dict:
    way = {**probe.way_of(name, probe.WAY), **way}
    with probe.second.wave(probe.mass(name)):
        m, dt, parts, states = probe.history(name, 0.0, periods, way["points"], way["step"])
        net = Net(Shapes(*KIND, (loaded_space.MU, m.m2, 1 / m.F), way["gauge"]), m, way["count"])
        moving = Moving(net, dt, way["damping"], way["reach"])
        turn = Turn(net, moving)
        waves = np.flatnonzero(~moving.turn)
        up = moving.sign[waves] > 0                                                         # with a positive frequency
        look = moving.look[waves]
        state = start = moving.modes[:, waves]
        kept, inside = product(start, start), [probe.between(states, dt, x) for x in GAUSS]
        out, pairs = {key: [] for key in PARTS}, np.zeros((periods // 50, sum(~up), sum(up)))
        alone = [np.argmin(abs(moving.omega[waves].real - x) + 9. * (up != (x > 0))) for x in (watch, -watch)]
        own, partner = [], []
        for i in range(periods * parts):
            state = moving.step(state, [(y[..., i], v[..., i]) for y, v in inside])
            if (i + 1) % parts:
                continue
            T, seen = look @ state, look @ turn(*(x[..., i + 1] for x in states[:2]))
            # how much of the turn there is, from the part with the opposite sign: nearly all of this is the turn
            amount = np.zeros(len(waves), complex)
            for rows, starts in ((~up, up), (up, ~up)):
                amount[starts] = np.linalg.lstsq(seen[rows, None], T[np.ix_(rows, starts)], rcond=None)[0][0]
            left = T - np.outer(seen, amount)
            other, rest = (x[np.ix_(~up, up)] for x in (T, left))
            own.append(T[alone[0], alone[0]])
            partner.append(left[alone[1], alone[0]])
            if len(pairs):
                late = min(i // parts // 50, len(pairs) - 1)
                pairs[late] = np.maximum(pairs[late], np.abs(rest))
            circle = np.abs(states[0][1][..., i + 2 - parts:i + 2] - m.still[1][:, None]).max()
            values = (norm(T[:, up]), norm(other), norm(T), norm(rest), norm(left),
                      abs(np.vdot(seen[~up], np.linalg.svd(other)[0][:, 0])) / np.linalg.norm(seen[~up]),
                      np.linalg.norm(amount[up]), np.linalg.norm(seen), norm(product(state, state) - kept), circle)
            for key, value in zip(PARTS, values):
                out[key].append(float(f"{value:.4g}"))
        omega, minus = moving.omega[waves][up].real, -moving.omega[waves][~up].real
        best = [np.unravel_index(np.argsort(-x, axis=None)[:3], x.shape) for x in pairs]
    return {"exchange_time": float(m.packet.time), "tones": m.packet.tone[:2].tolist(), "modes": omega.tolist(), **out,
            "pairs": [[[float(minus[i]), float(omega[j]), float(f"{x[i, j]:.3g}")] for i, j in zip(*at)]
                      for x, at in zip(pairs, best)],
            **({"watched": watched(moving.omega[waves][alone[0]].real, m.packet.time, np.array(own), np.array(partner),
                                   states, dt)} if watch else {})}


def call(job) -> dict:
    folder, name = job
    file = folder and folder / (name.replace(" ", "-") + ".json")
    if file and file.exists():
        return json.loads(file.read_text())
    done = push() if name == "push" else follow(name.removesuffix(" again"), **CASES[name])
    if file:
        file.write_text(json.dumps(done))
    return done


def main() -> int:
    kept = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if kept:
        kept.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        *done, source = pool.map(call, [(kept, name) for name in (*CASES, "push")])
    done = dict(zip(CASES, done))
    now = datetime.now(timezone.utc)
    folder = probe.first.HERE / "runs" / (now.strftime("%Y%m%dT%H%M%SZ") + "_loaded_shapes_turn_probe")
    folder.mkdir(parents=True)
    result = {"timestamp_utc": now.isoformat(), "verdict_class": "EXPLORATORY_RUNS_WITHOUT_A_VERDICT", "done": done,
              "push": source}
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))
    (folder / "probe.json").write_text(text + "\n")
    for name, x in done.items():
        print(name, {key: max(x[key]) for key in PARTS})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
