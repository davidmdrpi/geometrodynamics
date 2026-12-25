"""Registered test: can the neck keep the action that a wave gives it, without an outside agent?

Two ways are tried. A second swing, the neck's own breathing, could take the action over. Or the volume is free to
change its size. Then the wave passes the detector's frequency only once.

Protocol, fixed before the run: docs/kept_action_prereg.md. Results: docs/kept_action.md. After the review of the
registered run the judge became stricter, as the report says. The registered code is that of commit bdfcfe0.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.kept_action_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from geometrodynamics.bulk.smooth_neck import GRAVITY
from geometrodynamics.waves.flux_exchange import MovingNeck
from geometrodynamics.waves.free_volume import FreeVolume

HERE = Path(__file__).resolve().parent
NECKS = ((0.075, 0.50), (0.105, 0.64), (0.16, 0.66))                      # b and q^2 / b^4
BREATHING = ((0.19, 0.3563), (0.23, 0.3801))                              # the radius swings twice as fast as Pi
PHASES = {"0": 0.0, "90": math.pi / 2}
TINY, SMALL, MIDDLE, LARGE = 0.01, 0.1, 0.3, 1.0                          # action of the packet over b^3
LIGHTER, OTHER_MASSES = 0.8, {"lighter": 0.72, "heavier": 0.88}           # mass of the vector over the tuned one
WINDOW, FAR = (1.8, 2.0), 3.5                                             # sizes of the volume. It starts with 1
TURN, ABOVE = 1.7, 1.5                                                    # size where it turns, and where it is judged
ENDS = {"small": WINDOW[1], "large": WINDOW[1], "mass": WINDOW[1], "speed": WINDOW[1], "finer": WINDOW[1], "turn": 1.0,
        "next": FAR}                                                      # the size at which each passage has to end
SLOWNESS = (2.0, 1.0, 0.5)                                                # 1 - exp(-slowness) should go over
FINER = {"accuracy": ({}, 1e-9), "mesh": ({"cells": (12, 3, 12), "order": 12}, 1e-7),
         "modes": ({"cells": (12, 3, 12), "order": 12, "waves": 48, "swings": 8, "forms": 40}, 1e-7)}
LIMITS = {"G1": 1e-6, "G2": 0.005, "G3": 0.02, "G4": 1e-4, "P1_breathing": 0.5, "P1_first": 1.5, "P1_half": 12.0,
          "P2": 0.98, "P2_detector": 0.9, "P2_held": (0.95, 0.05), "P3": 0.85, "P4": 0.95, "P5": 0.08, "P6": 0.9,
          "P6_back": 0.9, "P7_time": 15.0, "P7_left": 0.1, "P7_next": 0.9, "P8": 0.05}


def label(neck) -> str:
    return f"b={neck[0]} Q={neck[1]}"


def design(b: float, flux: float) -> dict:
    s = FreeVolume(b, flux, detuned=LIGHTER)
    size, g, slope = s.crossing()
    modes = {str(a): s.modes(a) for a in (1.0, size, WINDOW[1], FAR)}
    slow = 2 * math.pi * g * g / slope                                    # the speed that makes the slowness 1
    return {"mass": s.mass, "crossing": size, "coupling": g, "slope": slope, "exchange_time": math.pi / (2 * g),
            "round_trip": s.round_trip, "next_crossing": s.crossing(1)[0], "speed_for_slowness_1": slow,
            "slowness_for_b3": slow * 2 * size / math.sqrt(GRAVITY * s.frequency * b ** 3),
            "waves_times_size": {a: (m.waves[:3] * float(a)).tolist() for a, m in modes.items()},
            "detector": {a: m.detector for a, m in modes.items()},
            "detector_in_the_packet": 1 - float(modes["1.0"].is_wave[0].max())}


def longest(times, holds) -> float:
    """The longest time without a break in which ``holds`` is true at every sample"""
    edges = np.flatnonzero(np.diff(np.concatenate([[False], holds, [False]]).astype(int)))
    return float(max((times[j - 1] - times[i] for i, j in zip(edges[::2], edges[1::2])), default=0.0))


def passage(b: float, flux: float, action: float, phase: float = 0.0, *, lighter: float = LIGHTER,
            slowness: float = None, turn: float = None, last: float = WINDOW[1], alone: bool = False,
            check: bool = False, accuracy: float = 1e-7, **options) -> dict:
    """A packet in a volume that moves by itself. Actions are over that of the packet, times over the exchange time.

    An empty volume is at rest, unless a ``slowness`` at the crossing is asked for, or a size where it has to ``turn``.
    In this last case the run ends when the volume is back at its first size. If the neck opens, or if the volume does
    not reach its last size, there are no shares. The packet is a common swing, or the first wave ``alone``.
    """
    s, J = FreeVolume(b, flux, detuned=lighter, **options), action * b ** 3
    size, g, slope = s.crossing()
    weight, time = GRAVITY * s.frequency * J / 4, math.pi / (2 * g)       # weight = (size * speed)^2 with no excess
    if slowness:
        s.excess = (2 * math.pi * g * g / (slope * slowness)) ** 2 - weight / size ** 2
    if turn:
        s.excess, last = -weight / turn ** 2, 1.0
    start = s.start(action, phase, alone=alone)
    run = s.follow(start, 1e6, last, accuracy)
    end = run.t[-1]
    radius = np.exp(s.tip @ run.y[:len(s.swing)])
    out = {"excess": s.excess, "speed_at_the_start": s.speed(start), "duration": end / time, "steps": len(run.t),
           "radius": [float(radius.min()), float(radius.max())], "opened": run.opened, "arrived": run.arrived}
    if not run.arrived:
        return out

    def look(t):
        x = run.sol(t)
        shares = s.shares(x)
        return [t / time, x[-2], shares.kept / action, shares.detector / action, *(shares.waves[:2] / action)]

    history = np.array([look(t) for t in np.linspace(0, end, 401)])       # time, size, kept, detector, waves 1 and 2
    times, sizes, kept = history[:, 0] * time, history[:, 1], history[:, 2]
    if turn:
        window = times[sizes > ABOVE][[0, -1]]
    else:
        window = np.interp(WINDOW, sizes, times)
    judged = np.array([look(t) for t in np.linspace(*window, 161)])
    moves = [s.speed(run.sol(t)) for t in times]
    out.update(
        least_kept=float(judged[:, 2].min()), mean_kept=float(judged[:, 2].mean()),
        least_detector=float(judged[:, 3].min()), at_the_end=history[-1].tolist(), largest_size=float(sizes.max()),
        time_above_half=longest(history[:, 0], kept > 0.5), history=history[::8].tolist(),
        detector_above_half=longest(history[:, 0], history[:, 3] > 0.5), detector_at_the_start=float(history[0, 3]),
        speed_at_the_crossing=float(moves[int(np.argmax(sizes >= size))]),
        constraint=float(np.max(np.abs([s.total(run.sol(t)) for t in times[::10]])) / (s.frequency * J)),
        energy=[s.load(run.sol(t)) / (s.frequency * J) for t in (0, end)])
    if check:
        neck = SimpleNamespace(sol=lambda t: run.sol(t)[:-2])
        out["einstein"] = s.einstein(neck, (np.arange(40) + 0.5) / 40 * end)
    return out


def held(b: float, flux: float) -> dict:
    """The wave alone, in a volume that is held at the size where wave and detector swing at the same rate"""
    s = FreeVolume(b, flux, detuned=LIGHTER, fixed=True)
    size, g, _ = s.crossing()
    run = s.follow(s.start(TINY, size=size, alone=True), math.pi / g)
    if run.opened:
        return {}
    return {when: s.shares(run.sol(x * math.pi / g)).detector / TINY for when, x in (("once", 0.5), ("twice", 1.0))}


def same(b: float, flux: float) -> float:
    """The largest difference to ``MovingNeck`` if the volume is held at its first size, over the largest amplitude"""
    s = FreeVolume(b, flux, fixed=True)
    old = MovingNeck(b, flux, waves=len(s.omega), swings=len(s.swing), forms=len(s.tone))
    start = old.packet(LARGE)
    x, y = old.run(start, 2 * s.time), s.follow(np.append(start, [1.0, 0.0]), 2 * s.time, accuracy=1e-10)
    return float(np.max([np.abs(x.sol(t) - y.sol(t)[:-2]).max() for t in np.linspace(0, 2 * s.time, 50)])
                 / np.abs(start).max())


def second_swing(b: float, flux: float, action: float, phase: float, longest: float = 14.0) -> dict:
    """The volume is at rest. Times are over the exchange time, energies over wJ."""
    s, J = MovingNeck(b, flux, waves=24, swings=8, forms=20), action * b ** 3
    run = s.run(s.packet(action, phase), longest * s.time)
    out = {"ratio": math.sqrt(s.swing[0]) / (2 * s.frequency), "exchange_time": s.time, "opened": run.status == 1}
    if run.status == 1:
        return out
    t = np.linspace(0, run.t[-1], 4000)
    states, n = [run.sol(x) for x in t], len(s.swing)
    detector, waves = np.array([s.actions(x)[:2] for x in states]).T / J
    breathing = np.array([(x[n] ** 2 + s.swing[0] * x[0] ** 2) / 2 for x in states]) / (s.frequency * J)
    out.update(most_in_the_breathing=float(breathing.max()), most_in_the_detector=float(detector.max()),
               history=np.stack([t / s.time, detector, waves, breathing])[:, ::40].T.tolist())
    empty = int(np.argmax(waves < 0.2))
    if waves[empty] < 0.2:
        out["empty_after"] = float(t[empty] / s.time)
        for name, level in (("first_back", 0.2), ("half_back", 0.5)):
            again = waves[empty:] > level
            out[name] = float((t[empty + int(np.argmax(again))] - t[empty]) / s.time) if again.any() else None
    return out


def call(job):
    name, arguments, options = job
    return globals()[name](*arguments, **options)


def jobs() -> dict:
    """All that the protocol asks for. The longest runs come first."""
    work = {}
    for name, (options, accuracy) in FINER.items():
        work["finer", name] = ("passage", (*NECKS[0], LARGE), {**options, "accuracy": accuracy})
    for neck in NECKS:
        work["turn", label(neck)] = ("passage", (*neck, MIDDLE), {"turn": TURN})
        work["next", label(neck)] = ("passage", (*neck, MIDDLE), {"last": FAR})
        for phase, angle in PHASES.items():
            work["small", label(neck), phase] = ("passage", (*neck, SMALL, angle), {"check": True})
        for name, lighter in OTHER_MASSES.items():
            work["mass", label(neck), name] = ("passage", (*neck, MIDDLE), {"lighter": lighter})
        for phase, angle in PHASES.items():
            work["large", label(neck), phase] = ("passage", (*neck, LARGE, angle), {"check": True})
        for n in SLOWNESS:
            work["speed", label(neck), str(n)] = ("passage", (*neck, TINY), {"slowness": n})
        for name in ("design", "same", "held"):
            work[name, label(neck)] = (name, neck, {})
    for neck in BREATHING:
        for phase, angle in PHASES.items():
            work["breathing", label(neck), phase] = ("second_swing", (*neck, SMALL, angle), {})
    return work


def unfinished(kind: str, run: dict) -> bool:
    """Whether a passage stopped before its last size, although the neck did not open"""
    return not run["opened"] and not ("at_the_end" in run and abs(run["at_the_end"][1] - ENDS[kind]) < 1e-6)


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive.

    There is none for a partial run, and none if a passage did not reach its last size.
    """
    differs = sorted(" ".join(name) for name in set(jobs()) ^ set(done))
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    stopped = sorted(" ".join(name) for name, x in done.items() if name[0] in ENDS and unfinished(name[0], x))
    if stopped:
        return {"tests": [], "failed_predictions": [], "verdict_class": "UNRESOLVED_PASSAGE_STOPPED_EARLY",
                "stopped_early": stopped}

    def runs(kind, *names):
        return [done[(kind, label(neck), *names)] for neck in NECKS]

    def values(those, name):                                              # None if the neck opened
        return [x.get(name) for x in those]

    def least(those, limit):
        return all(v is not None and v >= limit for v in those)

    def most(those, limit):
        return all(v is not None and v <= limit for v in those)

    small, large = ([x for phase in PHASES for x in runs(size, phase)] for size in ("small", "large"))
    packets = small + large
    first = done["large", label(NECKS[0]), "0"].get("mean_kept")
    change = {}
    for name in FINER:
        finer = done["finer", name].get("mean_kept")
        change[name] = None if None in (first, finer) else abs(finer - first)
    left = [[x["einstein"][name] for name in ("circle", "sphere", "momentum", "energy")] for x in packets
            if not x["opened"]]
    every = [x for name, x in done.items() if name[0] in ("small", "large", "turn", "next", "mass", "speed")]
    constraints = [x["constraint"] for x in every if not x["opened"]]
    finite = bool(constraints) and all(v is not None and math.isfinite(v) for v in constraints)
    constraint = max(constraints) if finite else None                     # max() alone can skip a value that is not
    swings = [done["breathing", label(neck), phase] for neck in BREATHING for phase in PHASES]
    other_masses = [x for name in OTHER_MASSES for x in runs("mass", name)]
    speeds = [[n, x.get("mean_kept"), 1 - math.exp(-n)] for n in SLOWNESS for x in runs("speed", str(n))]
    turned = [[x.get("least_kept"), x["at_the_end"][4] if "at_the_end" in x else None] for x in runs("turn")]
    later = [[x.get("time_above_half"), *(x["at_the_end"][i] if "at_the_end" in x else None for i in (2, 5))]
             for x in runs("next")]
    once, twice = (values(runs("held"), name) for name in ("once", "twice"))
    radii = [[x["radius"][0] - 1, x["radius"][1] - 1] for x in packets]
    checks = [
        {"name": "G1_in_a_held_volume_it_is_the_old_model", "value": runs("same"),
         "pass": most(runs("same"), LIMITS["G1"])},
        {"name": "G2_accuracy_mesh_and_modes", "value": change, "pass": most(change.values(), LIMITS["G2"])},
        {"name": "G3_einsteins_equations_hold_in_the_hole", "value": left,
         "pass": all(x < LIMITS["G3"] for row in left for x in row)},
        {"name": "G4_and_the_constraint_in_the_volume", "value": constraint,
         "pass": constraint is not None and constraint < LIMITS["G4"]},
        {"name": "P1_a_second_swing_does_not_keep_it",
         "value": [[x.get(name) for name in ("most_in_the_breathing", "first_back", "half_back")] for x in swings],
         "pass": least(values(swings, "most_in_the_breathing"), LIMITS["P1_breathing"])
                 and most(values(swings, "first_back"), LIMITS["P1_first"])
                 and most(values(swings, "half_back"), LIMITS["P1_half"])},
        {"name": "P2_in_a_free_volume_the_neck_keeps_it",
         "value": {"kept": values(small, "least_kept"), "detector alone": values(small, "least_detector"),
                   "volume held, once and twice the time": [once, twice]},
         "pass": least(values(small, "least_kept"), LIMITS["P2"])
                 and least(values(small, "least_detector"), LIMITS["P2_detector"])
                 and least(once, LIMITS["P2_held"][0]) and most(twice, LIMITS["P2_held"][1])},
        {"name": "P3_also_a_large_packet", "value": values(large, "least_kept"),
         "pass": least(values(large, "least_kept"), LIMITS["P3"])},
        {"name": "P4_the_mass_need_not_be_tuned", "value": values(other_masses, "least_kept"),
         "pass": least(values(other_masses, "least_kept"), LIMITS["P4"])},
        {"name": "P5_the_share_follows_from_the_speed", "value": speeds,
         "pass": all(x is not None and abs(x - y) <= LIMITS["P5"] for _, x, y in speeds)},
        {"name": "P6_if_the_volume_falls_back_the_wave_gets_it", "value": turned,
         "pass": least([x for x, _ in turned], LIMITS["P6"]) and least([y for _, y in turned], LIMITS["P6_back"])},
        {"name": "P7_if_it_grows_on_the_next_wave_does", "value": later,
         "pass": least([x[0] for x in later], LIMITS["P7_time"]) and most([x[1] for x in later], LIMITS["P7_left"])
                 and least([x[2] for x in later], LIMITS["P7_next"])},
        {"name": "P8_the_radius_holds", "value": radii,
         "pass": all(not x["opened"] for x in packets) and all(abs(x) <= LIMITS["P8"] for row in radii for x in row)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "THE_NECK_KEEPS_THE_ACTION_IN_A_BALANCED_VOLUME_THAT_IS_FREE_TO_GROW_IN_THIS_MODEL")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values())))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/kept_action_prereg.md",
            **judge(done), "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_kept_action_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("THE_NECK_KEEPS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
