"""Second registered test: do the vibrations of a closed space decide whether it keeps its wave packet?

The first test (loaded_space_probe.py) failed on one space, because one of its vibrations took the packet's action.
Protocol, fixed before the run: docs/loaded_space_second_prereg.md. Results: docs/loaded_space.md. It takes about
15 minutes on four cores.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_vibrations_probe
"""

from __future__ import annotations

import contextlib
import json
import math
import os
import re
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger import loaded_space_probe as first
from geometrodynamics.waves import loaded_space, vortex_packet
from geometrodynamics.waves.loaded_space import Loaded, follow

SPACES = {                  # b, q^2 / b^4, mass of the vortex field times b, share of the second flux, mass of the wave
    "K1": (0.05, 0.75, 3.0, 0.44, 1.5), "K2": (0.06, 0.75, 3.0, 0.44, 1.5), "K3": (0.085, 0.74, 3.5, 0.44, 1.5),
    "K4": (0.09, 0.86, 3.0, 0.27, 1.5), "K5": (0.11, 0.80, 3.0, 0.38, 1.5),
    "R1": (0.14, 0.74, 3.0, 0.44, 1.5), "R2": (0.075, 0.75, 3.0, 0.43, 1.5), "R3": (0.145, 0.75, 3.0, 0.43, 1.5),
    "L1": (0.13, 0.77, 3.0, 0.42, 1.5), "L2": (0.14, 0.80, 3.0, 0.38, 1.5), "L3": (0.135, 0.76, 4.0, 0.41, 1.5),
    "K5 heavier": (0.11, 0.80, 3.0, 0.38, 1.53), "L2 lighter": (0.14, 0.80, 3.0, 0.38, 1.3)}
# From the calculation at rest, actions in units of b^3: the smallest and the largest packet, the one of the test, the
# tolerance, and how much of the packet's action the vibrations can take
REST = {"K1": (0.0, 0.4016, 0.201, 2.882e-3, 0.004881), "K2": (0.0, 0.3317, 0.166, 2.312e-3, 0.01532),
        "K3": (0.0, 0.2074, 0.104, 1.657e-3, 0.06093), "K4": (0.0, 0.1666, 0.083, 3.908e-3, 0.01821),
        "K5": (0.0320, 0.2736, 0.153, 6.918e-4, 0.08188), "R1": (0.0, 0.0465, 0.023, 1.467e-3, 6.171),
        "R2": (0.0, 0.1675, 0.084, 3.286e-3, 1.487), "R3": (0.0, 0.0809, 0.040, 1.109e-3, 3.729),
        "L1": (0.0, 0.2088, 0.104, 3.701e-4, 0.5734), "L2": (0.0308, 0.2125, 0.122, 4.601e-4, 165),
        "L3": (0.0, 0.1813, 0.091, 5.933e-4, 1.802), "K5 heavier": (0.0314, 0.2683, 0.150, 6.777e-4, 32.96),
        "L2 lighter": (0.0353, 0.2440, 0.140, 5.263e-4, 0.01284)}
KEEP, KEEP_IN_RESONANCE = ("K1", "K2", "K3", "K4", "K5", "L2 lighter"), ("R1", "R2", "R3")
LOSE = ("L1", "L2", "L3", "K5 heavier")
SMALL, GRIDS = 0.07, {True: ((56, 0.20), (64, 0.20)), False: first.GRIDS}     # a smaller neck needs more points
LIMITS = {"G1": 1e-7, "G2_range": 0.002, "G2_rim": 0.01, "G2_takes": 0.05, "G3_circle": 0.002, "G3_detector": 0.01,
          "G3_end": 0.1, "G4": 1e-5, "circle": 0.05, "full": 0.9, "empty": 0.1, "P4": (0.4, 1.0, 0.02)}


@contextlib.contextmanager
def wave(mass: float):
    """The same equations with another mass of the wave. Elsewhere it is 1.5, which belongs to conformal coupling"""
    usual, vortex_packet.MU, loaded_space.MU = vortex_packet.MU, mass ** 2, mass ** 2
    try:
        yield
    finally:
        vortex_packet.MU = loaded_space.MU = usual


def space(name: str) -> dict:
    """Built like the spaces of the first test, for the mass of the wave that ``wave`` has set"""
    first.SPACES[name] = SPACES[name][:4]
    try:
        return first.space(name)
    finally:
        del first.SPACES[name]


def rest(name: str, load: float | None = None, points: int = 56) -> dict:
    """Everything that the predictions use, without any evolution"""
    b3 = SPACES[name][0] ** 3
    with wave(SPACES[name][4]):
        p = space(name)
        found = Loaded(p, points).span()
        load = load or (REST[name][2] if name in REST else round(sum(found) / 2, 3))
        m = Loaded(p, points).rest(load * b3)
        speed, part = m.vibrations()
        i, j = np.unravel_index(np.argmax(part), part.shape)
        w = m.packet.tone[:2]
        return {"range": [float(x) for x in found], "load": load, "rim": list(m.rim() or (math.nan, math.nan)),
                "left": float(m.left), "errors": [float(x) for x in p["solution"].errors()],
                "exchange_time": float(m.packet.time), "tones": w.tolist(), "fluxes": [float(x) for x in m.fluxes],
                "slow": [first.pair(z) for z in m.slow],
                "mismatch": [m.matched(a) / b3 - load for a in (0, math.pi / 2)], "takes": float(part.sum()),
                "strongest": {"part": float(part[i, j]), "frequency": float(speed[i]),
                              "packet": float([2 * w[0], w[0] + w[1], 2 * w[1]][j])}}


def run(name: str, n: int, dt: float) -> dict:
    """Follow the two matched packets on one grid"""
    with wave(SPACES[name][4]):
        m = Loaded(space(name), n).rest(REST[name][2] * SPACES[name][0] ** 3)
        return follow(m, [m.solve(m.matched(a), a) for a in (0, math.pi / 2)], first.LONG, dt, first.LOST)


def grids(name: str) -> tuple:
    return GRIDS[SPACES[name][0] < SMALL]


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def run_all() -> dict:
    """The runs with the smallest necks come first, because they take longest"""
    runs = {(name, *grid): ("run", (name, *grid)) for name in sorted(SPACES, key=lambda x: SPACES[x][0])
            for grid in grids(name)[::-1]}
    work = {**runs, **{name: ("rest", (name,)) for name in SPACES}}
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values())))
    pairs = {name: [done[(name, *grid)] for grid in grids(name)] for name in SPACES}
    return {name: {"rest": done[name], "packets": [first.summary(pair, i) for i in range(2)]}
            for name, pair in pairs.items()}


def stays(x: dict) -> bool:
    return x["why"] == ["held", "held"]


def lost(x: dict) -> bool:
    return "held" not in x["why"]


def near(a: float, b: float, limit: float) -> bool:
    """False for anything that is not a number"""
    return abs(a - b) <= limit


def one_story(x: dict) -> bool:
    if stays(x):
        return near(x["apart"]["circle"], 0, LIMITS["G3_circle"]) and near(x["apart"]["detector"], 0,
                                                                           LIMITS["G3_detector"])
    return lost(x) and near(*x["end"], LIMITS["G3_end"] * max(x["end"]))


def missing_part(x: dict, takes: float) -> bool:
    """Does the detector miss about what the vibrations can take?"""
    low, high, room = LIMITS["P4"]
    return low * takes <= 1 - x["full"] <= high * takes + room


def complete(x: dict) -> bool:
    """Does a case have its calculation at rest and both packets, each with a full record?"""
    plan, packets = x.get("rest", {}), x.get("packets", ())
    return (first.at_rest(plan) and "takes" in plan and len(packets) == 2
            and all(first.complete(y, first.LONG) for y in packets))


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive. Without the 13 cases, each with
    both packets on both grids, there is no verdict"""
    differs = sorted(set(SPACES) ^ set(done)) or [name for name in SPACES if not complete(done[name])]
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    plans, packets = ({name: done[name][key] for name in SPACES} for key in ("rest", "packets"))
    misses = {name: [abs(a - b) for a, b in zip(plans[name]["range"], numbers)]
              + [abs(plans[name][key] / b - 1) if key == "takes" else abs(plans[name][key][1] / b - 1)
                 for key, b in zip(("rim", "takes"), numbers[3:])] for name, numbers in REST.items()}
    every = {f"{name} {i}": x for name, pair in packets.items() for i, x in enumerate(pair)}
    checks = [
        {"name": "G1_the_spaces_are_at_rest", "value": {name: [*p["errors"], p["left"]] for name, p in plans.items()},
         "pass": all(near(x, 0, LIMITS["G1"]) for p in plans.values() for x in (*p["errors"], p["left"]))},
        {"name": "G2_the_numbers_at_rest_are_those_of_the_protocol", "value": misses,
         "pass": all(near(x, 0, LIMITS[key]) for miss in misses.values()
                     for x, key in zip(miss, ("G2_range", "G2_range", "G2_rim", "G2_takes")))},
        {"name": "G3_two_grids_tell_the_same_story", "value": [key for key, x in every.items() if not one_story(x)],
         "pass": all(map(one_story, every.values()))},
        {"name": "G4_the_constraint_stays_small", "value": max(max(x["constraint"]) for x in every.values()),
         "pass": all(near(c, 0, LIMITS["G4"]) for x in every.values() for c in x["constraint"])},
        {"name": "P1_the_packet_stays_if_no_vibration_can_take_much_of_it",
         "value": {name: [[max(x["circle"]), x["full"], x["empty"], x["end"]] for x in packets[name]] for name in KEEP},
         "pass": all(stays(x) and max(x["circle"]) <= LIMITS["circle"] and x["full"] >= LIMITS["full"]
                     and x["empty"] <= LIMITS["empty"] for name in KEEP for x in packets[name])},
        {"name": "P2_it_is_lost_if_a_vibration_can_take_much_more_than_the_tolerance",
         "value": {name: [x["end"] for x in packets[name]] for name in LOSE},
         "pass": all(lost(x) for name in LOSE for x in packets[name])},
        {"name": "P3_with_a_large_tolerance_it_stays_in_spite_of_the_resonance_but_the_detector_is_not_always_full",
         "value": {name: [[max(x["circle"]), x["full"], x["empty"], x["end"]] for x in packets[name]]
                   for name in KEEP_IN_RESONANCE},
         "pass": all(stays(x) and x["full"] < LIMITS["full"] for name in KEEP_IN_RESONANCE for x in packets[name])},
        {"name": "P4_the_detector_misses_about_what_the_vibrations_can_take",
         "value": {name: [plans[name]["takes"], *(1 - x["full"] for x in packets[name])] for name in KEEP},
         "pass": all(missing_part(x, plans[name]["takes"]) for name in KEEP for x in packets[name])},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "THE_VIBRATIONS_OF_THE_SPACE_DECIDE_WHETHER_IT_KEEPS_ITS_PACKET")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe() -> dict:
    done = run_all()
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/loaded_space_second_prereg.md",
            **judge(done), "done": done}


def main() -> int:
    result = run_probe()
    now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    folder = first.HERE / "runs" / (now + "_loaded_space_vibrations_probe")
    folder.mkdir(parents=True)
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))      # short lists
    (folder / "probe.json").write_text(text + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("THE_VIBRATIONS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
