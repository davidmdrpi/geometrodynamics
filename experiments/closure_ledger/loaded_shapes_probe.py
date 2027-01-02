"""Registered test: do bumps or gravitational waves grow in a closed space that holds a wave packet?

Protocol, fixed before the run: docs/loaded_shapes_prereg.md. It takes about seven hours on four cores.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_shapes_probe
"""

from __future__ import annotations

import functools
import json
import math
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from experiments.closure_ledger import loaded_space_probe as first
from experiments.closure_ledger import loaded_space_vibrations_probe as second
from geometrodynamics.bulk.loaded_shapes import GAUSS, Moving, Net, Shapes, at_rest, numbers, product
from geometrodynamics.waves import loaded_space
from geometrodynamics.waves.loaded_space import Loaded, Stepper

SPACES = ("old", "A", "B", "C", "D", "F", "K1", "K2", "K3", "K4", "K5", "R1", "R2", "R3", "L2 lighter")
SEEN = ("old", "C", "F", "K1", "R1", "R3")                     # bumps were followed here with a packet beforehand
# degree k on the sphere, twice the spin J, waves m around the circle, and what the antipodal map does to the change
KINDS = ((1, 1, 0, -1), (2, 0, 0, 1), (2, 2, 0, 1), (3, 1, 0, -1), (3, 3, 0, -1), (4, 0, 0, 1),
         (0, 0, 1, 1), (0, 0, 1, -1), (1, 1, 1, 1), (1, 1, 1, -1))
FASTER = ((4, 2, 0, 1), (4, 4, 0, 1), (5, 1, 0, -1), (0, 0, 2, 1), (0, 0, 2, -1), (2, 0, 1, 1), (2, 0, 1, -1),
          (2, 2, 1, 1), (2, 2, 1, -1))                                                     # only looked at at rest
FALL = (1, 1, 0, 1)                                                                # BAM's rule does not allow this one
WAY = {"points": 52, "step": 0.4, "count": 24, "gauge": 1.0, "damping": 3.0, "reach": 5.2}
OTHER_WAY = {"points": 60, "step": 0.3, "count": 28, "gauge": 0.5, "damping": 2.0, "reach": 5.2}
TWICE = ("A", "K1", "K5", "R2")                                                            # calculated in both ways
LONG, SHORT, WINDOW, SMALL = 100, 25, 5, 0.075         # exchange times; a smaller neck needs more points
LIMITS = {"growing": 1e-3, "G1": 1e-7, "G2": 0.1, "G3": 0.05, "G4_true": 0.03, "G4_partner": 0.02,
          "P2": (1.99, 2.0, 0.5), "P3_true": 1.2, "P3_partner": 0.2, "P4": (1.0, 1.3)}
PARTS = ("true", "partner", "defect")
SHAKES = [("A", 0, 0.1, offset) for offset in (0.0, 1.0, 3.0)] + [("K5", 1, 0.1, 0.0, KINDS[1])]


def way_of(name: str, way: dict) -> dict:
    return {**way, "points": way["points"] + 8} if radius(name) < SMALL else way


def radius(name: str) -> float:
    return (second if name in second.SPACES else first).SPACES[name][0]


def model(name: str, points: int, loaded: bool = True):
    """The space with the fluxes of its packet, or without any packet, for the mass of the wave that is in use"""
    if name in second.SPACES:
        space, load = second.space(name), second.REST[name][2] * second.SPACES[name][0] ** 3
    else:
        space, load = first.space(name), first.REST[name][2] * first.SPACES[name][0] ** 3
    m = Loaded(space, points)
    return m.rest(load) if loaded else m


def mass(name: str) -> float:
    return second.SPACES[name][4] if name in second.SPACES else 1.5


@functools.lru_cache(1)
def history(name: str, phase: float, periods: int, points: int, step: float):
    """The round motion with the packet inside: the model, the time step, and the states at its steps with their slopes

    The steps fit into the exchange time. Call it inside ``second.wave``."""
    m = model(name, points)
    start = m.solve(m.matched(phase), phase)
    parts = math.ceil(m.packet.time / step)
    dt = m.packet.time / parts
    y, v = (a[..., None].copy() for a in start[:2])
    wide, stepper, rows = m.wide(), Stepper(m, dt), []
    for _ in range(periods * parts + 1):
        rows.append((y[..., 0], v[..., 0], wide.rhs(y, v)[..., 0]))
        y, v, good = stepper.step(y, v)
        if not good.all():
            raise ArithmeticError("the round space could not be followed")
    return m, dt, parts, tuple(np.stack(a, -1) for a in zip(*rows))


def between(states, dt: float, x: float):
    """State at the fraction x of every step, from the values and two slopes at both ends"""
    (y0, v0, a0), (y1, v1, a1) = ([a[..., part] * dt ** i for i, a in enumerate(states)]
                                  for part in (slice(None, -1), slice(1, None)))
    far = y1 - y0
    c = (y0, v0, a0 / 2, 10 * far - 6 * v0 - 4 * v1 - 1.5 * a0 + 0.5 * a1, -15 * far + 8 * v0 + 7 * v1 + 1.5 * a0 - a1,
         6 * far - 3 * (v0 + v1) + 0.5 * (a1 - a0))
    return sum(a * x ** i for i, a in enumerate(c)), sum(i * a * x ** (i - 1) for i, a in enumerate(c) if i) / dt


def growth(name: str, kind, phase: float = 0.0, periods: int = LONG, **way) -> dict:
    """How much all small changes of one kind have grown after every exchange time.

    The vibrations of the space at rest with the packet's mean stress serve as units. ``true`` is the largest factor
    by which any sum of them has grown, and ``partner`` the largest part that has the opposite sign of frequency. A
    change can only grow for long with such a part, because the equations conserve the product of two changes.
    ``defect`` says how well the calculation conserves it. Without waves around the circle the changes are real, so
    that the starts with positive frequency are enough."""
    way = {**WAY, **way}
    with second.wave(mass(name)):
        m, dt, parts, states = history(name, phase, periods, way["points"], way["step"])
        net = Net(Shapes(*kind, (loaded_space.MU, m.m2, 1 / m.F), way["gauge"]), m, way["count"])
        moving = Moving(net, dt, way["damping"], way["reach"])
        waves = ~moving.turn
        out = {**{key: [] for key in PARTS}, "modes": [[float(w.real), int(s)] for w, s in zip(
            moving.omega[waves], moving.sign[waves]) if w.real > 0], "rounds": 0}
        if not waves.any():
            return {**out, **{key: [0.0] * periods for key in PARTS}}
        first_ones = waves & (moving.omega.real > 0) if kind[2] == 0 else waves
        state = start = moving.modes[:, first_ones]
        kept, inside = product(start, start), [between(states, dt, x) for x in GAUSS]
        for i in range(periods * parts):
            state = moving.step(state, [(y[..., i], v[..., i]) for y, v in inside])
            out["rounds"] = max(out["rounds"], moving.rounds)
            if (i + 1) % parts == 0:
                T = moving.look @ state
                other = T[moving.sign < 0][:, moving.sign[first_ones] > 0]
                for key, block in (("true", T[waves]), ("partner", other), ("defect", product(state, state) - kept)):
                    out[key].append(float(np.linalg.norm(block, 2)))
    return out


def rest(name: str) -> dict:
    """Everything about the space at rest: its numbers, all slow vibrations, and the fall that BAM's rule excludes"""
    def slow(of, kind, way, reach):
        net = Net(Shapes(*kind, (loaded_space.MU, of.m2, 1 / of.F), way["gauge"]), of, way["count"])
        return [[w.real, w.imag, action] for w, action in at_rest(net, reach, way["damping"])]

    def falls(of, way):
        """For this kind false changes grow too, but several times faster, and their rate depends on the damping"""
        return min((w[1] for w in slow(of, FALL, way, 0.1) if w[1] > LIMITS["growing"]), default=0.0)
    way, other = way_of(name, WAY), way_of(name, OTHER_WAY)
    with second.wave(mass(name)):
        m, again = model(name, way["points"]), model(name, other["points"])
        return {"radius": radius(name), "tones": m.packet.tone[:2].tolist(), "exchange_time": float(m.packet.time),
                "errors": [float(x) for x in m.p["solution"].errors()], "left": float(m.left),
                "slow": {label(kind): slow(m, kind, way, way["reach"]) for kind in KINDS + FASTER},
                "falls_when_empty": [falls(Loaded(of.p, len(of.ell)), x) for of, x in ((m, way), (again, other))]}


def label(kind) -> str:
    return "k{} 2J{} m{} {}".format(*kind[:3], "even" if kind[3] > 0 else "odd")


def shaken(name: str, which: int, size: float, offset: float, kind=KINDS[0]) -> dict:
    """A control without a packet's motion: one slow swing of the space is shaken by hand, close to twice the frequency
    of the slowest bump. The simple theory of such a resonance says how fast two of these bumps grow together."""
    way, N = way_of(name, WAY), 32
    with second.wave(mass(name)):
        m = model(name, way["points"])
        net = Net(Shapes(*kind, (loaded_space.MU, m.m2, 1 / m.F), way["gauge"]), m, way["count"])
        pattern = np.zeros_like(m.still)
        pattern[:6] = m.swing(which)
        pattern *= size / np.abs(pattern).max()

        def states(speed, t):
            return m.still + pattern * np.cos(speed * t), -speed * pattern * np.sin(speed * t)
        moving = Moving(net, 1.0, way["damping"], way["reach"])
        waves = np.flatnonzero(~moving.turn)
        i = waves[np.argmin(np.where(moving.omega[waves].real > 0, moving.omega[waves].real, np.inf))]
        j = waves[np.argmin(np.abs(moving.omega[waves] + moving.omega[i].real))]
        bump, rate = float(moving.omega[i].real), 0
        for t in (np.arange(8) + 0.5) * np.pi / bump / 8:                       # first harmonic of the coupling of both
            M, G, back, S = net.matrices(numbers(m, *states(2 * bump, t), way["damping"]))
            c, p = np.split(moving.modes[:, j], 2)
            speed = np.linalg.solve(M, p - G @ c)
            rate = rate + moving.look[i] @ np.concatenate([speed, back @ speed - S @ c]) * np.exp(2j * bump * t) / 8
        rate = float(abs(rate))
        speed = 2 * bump + offset * rate
        dt = 2 * np.pi / speed / N
        moving = Moving(net, dt, way["damping"], way["reach"])
        state = moving.modes[:, waves]
        for n in range(N):
            state = moving.step(state, [states(speed, (n + x) * dt) for x in GAUSS])
        found = math.log(np.abs(np.linalg.eigvals(moving.look[waves] @ state)).max()) / N / dt
        return {"bump": bump, "first_order": rate, "offset": offset, "found": float(found),
                "expected": rate * math.sqrt(max(0.0, 1 - offset ** 2 / 4))}


def length(kind, key: str = "long") -> int:
    """Exchange times. Waves around the circle are so fast that the packet can't drive two of them together"""
    return LONG if key == "long" and kind[2] == 0 else SHORT


def many(name: str, kinds, key: str) -> dict:
    """Several kinds of changes on the same round motion. For every WINDOW exchange times only the largest is kept"""
    way, out = way_of(name, WAY if key == "long" else OTHER_WAY), {}
    for kind in kinds:
        periods = length(kind, key)
        found = growth(name, kind, 0.0, periods, **way)
        for part in PARTS:
            found[part] = [float(f"{max(found[part][i:i + WINDOW]):.4g}") for i in range(0, periods, WINDOW)]
        out[label(kind)] = found
    return out


def call(job):
    """The result of one job. If there is a folder for finished jobs, an interrupted run can go on from there"""
    folder, key, name, arguments = job
    file = folder and folder / ("_".join(map(str, key)).replace(" ", "-") + ".json")
    if file and file.exists():
        return json.loads(file.read_text())
    done = globals()[name](*arguments)
    if file:
        file.write_text(json.dumps(done))
    return done


def run_all(folder: Path | None = None) -> dict:
    parts = (KINDS[0:1], KINDS[2:3], KINDS[4:5], KINDS[1:2] + KINDS[3:4] + KINDS[5:6], KINDS[6:])
    work = {(key, name, i): ("many", (name, part, key)) for key, names in (("long", SPACES), ("short", TWICE))
            for i in range(len(parts)) for name in sorted(names, key=radius) for part in parts[i:i + 1]}
    work |= {("rest", name): ("rest", (name,)) for name in SPACES}
    work |= {("shaken", i): ("shaken", job) for i, job in enumerate(SHAKES)}
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, [(folder, key, *job) for key, job in work.items()])))
    out = {"rest": {name: done["rest", name] for name in SPACES}, "shaken": [done["shaken", i] for i in range(len(SHAKES))]}
    for key, names in (("long", SPACES), ("short", TWICE)):
        out[key] = {name: functools.reduce(dict.__or__, (done[key, name, i] for i in range(len(parts))))
                    for name in names}
    return out


def real(mode) -> bool:
    """A vibration that neither grows nor dies out"""
    return abs(mode[1]) <= LIMITS["growing"]


def complete(done: dict) -> list:
    """The places where the record is not that of the protocol"""
    wrong = [key for key in ("rest", "long", "short") if set(done.get(key, ())) != set(TWICE if key == "short" else SPACES)]
    if wrong or len(done.get("shaken", ())) != len(SHAKES):
        return wrong or ["shaken"]
    wrong = [f"rest {name}" for name, x in done["rest"].items()
             if set(x["slow"]) != set(map(label, KINDS + FASTER)) or not all(x["slow"][label(kind)] for kind in KINDS[:6])]
    for key in ("long", "short"):
        for name, kinds in done[key].items():
            if set(kinds) != set(map(label, KINDS)) or any(
                    len(x := kinds[label(kind)][part]) != length(kind, key) // WINDOW or not all(map(math.isfinite, x))
                    for kind in KINDS for part in PARTS):
                wrong.append(f"{key} {name}")
    return wrong


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive"""
    wrong = complete(done)
    if wrong:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": wrong}
    at, L = done["rest"], LIMITS

    def worst(key, part, names=SPACES):
        return {name: max(max(x[part]) for x in done[key][name].values()) for name in names}

    def both(part):
        few = SHORT // WINDOW
        return {name: max(abs(max(done["long"][name][kind][part][:few]) - max(done["short"][name][kind][part]))
                          for kind in map(label, KINDS)) for name in TWICE}
    slow = {name: [mode for modes in x["slow"].values() for mode in modes] for name, x in at.items()}
    growing = {name: [mode for mode in modes if mode[1] > L["growing"]] for name, modes in slow.items()}
    vibrations = {name: [mode for mode in modes if real(mode)] for name, modes in slow.items()}
    slowest = {name: min(mode[0] for mode in modes) for name, modes in vibrations.items()}
    falls = {name: [rate / x["radius"] for rate in x["falls_when_empty"]] for name, x in at.items()}
    differ, apart = both("partner"), both("true")
    true, partner, defect = (worst("long", part) for part in ("true", "partner", "defect"))
    checks = [
        {"name": "G1_the_spaces_are_at_rest", "value": {name: [*x["errors"], x["left"]] for name, x in at.items()},
         "pass": all(abs(v) <= L["G1"] for x in at.values() for v in (*x["errors"], x["left"]))},
        {"name": "G2_growth_by_hand_has_the_rate_of_the_simple_theory", "value": done["shaken"],
         "pass": all(abs(x["found"] - x["expected"]) <= L["G2"] * x["first_order"] for x in done["shaken"])},
        {"name": "G3_the_conserved_product_stays", "value": defect, "pass": max(defect.values()) <= L["G3"]},
        {"name": "G4_two_ways_agree", "value": {name: [apart[name], differ[name]] for name in TWICE},
         "pass": max(apart.values()) <= L["G4_true"] and max(differ.values()) <= L["G4_partner"]},
        {"name": "P1_at_rest_nothing_grows_that_the_rule_allows", "value": growing,
         "pass": not any(growing.values()) and all(mode[2] > 0 for modes in vibrations.values() for mode in modes)},
        {"name": "P2_two_of_the_slowest_bumps_are_too_fast_for_the_packet",
         "value": {name: [slowest[name], 2 * max(at[name]["tones"])] for name in SPACES},
         "pass": all(L["P2"][0] <= slowest[name] <= L["P2"][1] and 2 * slowest[name] - 2 * max(at[name]["tones"]) >= L["P2"][2]
                     for name in SPACES)},
        {"name": "P3_with_the_packet_inside_nothing_grows_for_100_exchange_times",
         "value": {name: [true[name], partner[name]] for name in SPACES},
         "pass": max(true.values()) <= L["P3_true"] and max(partner.values()) <= L["P3_partner"]},
        {"name": "P4_without_the_rule_the_necks_fall_towards_each_other", "value": falls,
         "pass": all(L["P4"][0] <= x <= L["P4"][1] for rates in falls.values() for x in rates)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "THE_LOADED_SPACES_KEEP_THEIR_SHAPE")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe(folder: Path | None = None) -> dict:
    done = json.loads(json.dumps(run_all(folder)))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/loaded_shapes_prereg.md",
            **judge(done), "done": done}


def main() -> int:
    kept = Path(sys.argv[1]) if len(sys.argv) > 1 else None                             # a folder for finished jobs
    if kept:
        kept.mkdir(parents=True, exist_ok=True)
    result = run_probe(kept)
    folder = first.HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_loaded_shapes_probe")
    folder.mkdir(parents=True)
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))      # short lists
    (folder / "probe.json").write_text(text + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("THE_LOADED") else 1


if __name__ == "__main__":
    raise SystemExit(main())
