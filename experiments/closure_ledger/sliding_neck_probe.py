#!/usr/bin/env python
"""Do the light beams survive when the neck can slide in its support?

Protocol: docs/sliding_neck_prereg.md (S1-S5, gate G4). Results: docs/light_beams.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.sliding_neck_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import light_beams as lb

HERE = Path(__file__).resolve().parent
ANGLES = (0.19, 0.22, 0.26)
RATIO = 5.0                                           # energy per charge at the crest, as in the first test
SOFT, FLUX, FIRM = 2.0, 6.0, 15.0                     # the support's tension falls as radius^-power
FINER = {"half_step": {"dt": 0.01}, "twice_the_shells": {"shells": 192}}
LIMITS = {"G4": 0.02, "S1_rate": 0.25, "S1_trips": 10, "S1_difference": 0.5, "S2": 0.9, "S3_difference": 0.15,
          "S3_weight": 0.15, "S4": 0.1, "S5": 0.02}


def round_trip(system):
    """``system.round_trip()`` with a look at the beams after every time step.

    Returns the part of the round trip after which mirrored shells differ by half their energy, or None.
    """
    system.kick(system.h / 2)
    for i in range(system.steps):
        system.drift(system.h)
        system.kick(system.h if i < system.steps - 1 else system.h / 2)
        if system.imbalance() >= LIMITS["S1_difference"]:
            return (i + 1) / system.steps
    return None


def transfer(a: float, power: float, frequency: float = None, *, layer: bool = True, **options) -> dict:
    """The packet of the first test for M* round trips, or until the beams break up.

    ``broken_after`` is the time, in round trips, at which mirrored shells first differ by half their energy. If the
    numbers overflow before that, ``overflow`` is true and the run decides nothing.
    """
    p = lb.plan(a, ratio=RATIO, layer=layer)
    action = p["b"] ** 2 * p["angle"] / 8
    p["frequency"] = frequency or p["frequency"]
    system = lb.SlidingNeck(p, action, power=power, **options)
    first, lost, share, difference, weight = system.energies(), [], [], [system.imbalance()], [system.weight()]
    last, trips, broken_after, overflow = first, round(p["contacts"]), None, False
    for n in range(trips):
        try:
            with np.errstate(over="raise", invalid="raise"):
                part = round_trip(system)
        except FloatingPointError:
            overflow = True
            break
        difference.append(system.imbalance())
        if part is not None:
            broken_after = n + part
            break
        lost.append(1 - system.odd_action() / action)
        share.append(system.detector_energy() / p["frequency"] / action)
        weight.append(system.weight())
        last = system.energies()
    return dict(lost=lost, share=share, difference=max(difference), weight=max(weight), trips=len(lost),
                complete=len(lost) == trips, broken_after=broken_after, overflow=overflow,
                change={x: float(last[x] - first[x]) / (p["frequency"] * action) for x in first})


def growth(a: float, power: float) -> dict:
    """Rate at which a difference of 1e-10 between beams without charge grows, and what ``runaway`` says."""
    p = lb.plan(a, ratio=RATIO)
    system = lb.SlidingNeck(p, power=power)
    system.charge, system.still = 0 * system.charge, 0 * system.still
    system.P[system.way > 0] *= 1 + 1e-10
    time, gap = [], []
    while not gap or gap[-1] < 1e-3:
        system.drift(system.h)
        time.append(len(time) * system.h)
        gap.append(abs(system.gap))
    time, gap = np.array(time), np.array(gap)
    fit = (gap > 1e-9) & (gap < 1e-4)
    return dict(rate=float(np.polyfit(time[fit], np.log(gap[fit]), 1)[0]), calculated=lb.runaway(p, power),
                period=p["period"])


def tuned(a: float, power: float) -> float:
    return lb.tune(lb.plan(a, ratio=RATIO), power)


def call(job):
    function, arguments, options = job
    return {"transfer": transfer, "growth": growth, "tuned": tuned}[function](*arguments, **options)


def judge(by_angle: dict, finer: dict) -> dict:
    """The gate, the predictions and the verdict, from the numbers in the archive."""
    rows = list(by_angle.values())
    held = [r[name] for r in rows for name in ("flux", "firm")]
    lasted = all(x["complete"] for x in held)
    fine = by_angle[min(by_angle, key=float)]["flux"]
    g4 = {name: abs(x["lost"] - fine["lost"]) for name, x in finer.items()}
    checks = [
        {"name": "G4_step_and_shells", "value": g4,
         "pass": max(g4.values()) < LIMITS["G4"] and all(x["complete"] for x in (fine, *finer.values()))},
        {"name": "S1_beams_run_apart_if_the_neck_slides_easily",
         "value": [[r["soft"][x] for x in ("rate", "calculated", "broken_after")] for r in rows],
         "pass": all(abs(r["soft"]["rate"] / r["soft"]["calculated"] - 1) <= LIMITS["S1_rate"]
                     and (r["soft"]["broken_after"] or math.inf) <= LIMITS["S1_trips"] for r in rows)},
        {"name": "S2_the_packet_loses_its_action_if_the_neck_resists", "value": [x["lost"] for x in held],
         "pass": lasted and min(x["lost"] for x in held) >= LIMITS["S2"]},
        {"name": "S3_the_beams_stay_alike_and_light", "value": [[x["difference"], x["weight"]] for x in held],
         "pass": lasted and all(x["difference"] <= LIMITS["S3_difference"] and x["weight"] <= LIMITS["S3_weight"]
                                for x in held)},
        {"name": "S4_without_retuning_the_detector_is_out_of_step", "value": [r["untuned"]["most_lost"] for r in rows],
         "pass": all(r["untuned"]["complete"] and r["untuned"]["most_lost"] <= LIMITS["S4"] for r in rows)},
        {"name": "S5_energy_balance", "value": [x["change"]["total"] for x in held],
         "pass": lasted and max(abs(x["change"]["total"]) for x in held) <= LIMITS["S5"]},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks[1:] if not c["pass"]]
    runs = [*finer.values(), *held, *(r[name] for r in rows for name in ("soft", "untuned"))]
    verdict = ("UNRESOLVED_OVERFLOW" if any(x["overflow"] for x in runs) else
               "UNRESOLVED_GATE_FAILURE" if not checks[0]["pass"] else
               "REGISTERED_PREDICTION_FAILED" if failed else "THE_NECK_MUST_RESIST_SLIDING_IN_THIS_MODEL")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe(angles=ANGLES) -> dict:
    fine = min(angles)
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        def run(work):
            return dict(zip(work, pool.map(call, work.values())))
        ordered = sorted(angles)
        w = run({(a, n): ("tuned", (a, n), {}) for a in ordered for n in (FLUX, FIRM)})
        work = {("finer", name): ("transfer", (fine, FLUX, w[fine, FLUX]), change) for name, change in FINER.items()}
        for a in ordered:
            work.update({(a, n): ("transfer", (a, n, w[a, n]), {}) for n in (FLUX, FIRM)})
            work[a, "untuned"] = ("transfer", (a, FIRM), {})
            work[a, SOFT] = ("transfer", (a, SOFT), {})
            work[a, "quarter"] = ("transfer", (a, SOFT), {"dt": 0.005})
            work[a, "growth"] = ("growth", (a, SOFT), {})
        done = run(work)

    def end(x: dict) -> dict:
        """A run without its lists. ``lost`` and ``detector`` are the last values."""
        return {**{k: v for k, v in x.items() if k not in ("lost", "share")},
                "lost": x["lost"][-1] if x["lost"] else 0.0, "detector": x["share"][-1] if x["share"] else 0.0}
    summary = {}
    for a in angles:
        p = lb.plan(a, ratio=RATIO)
        summary[str(a)] = {
            **{name: float(p[name]) for name in ("b", "gap", "energy", "weight", "layer", "angle", "contacts",
                                                 "frequency")},
            "soft": {**done[a, "growth"], **end(done[a, SOFT]),
                     "broken_after_with_a_quarter_of_the_step": done[a, "quarter"]["broken_after"]},
            "untuned": {**end(done[a, "untuned"]), "most_lost": max(done[a, "untuned"]["lost"], default=0.0)},
            **{name: {"power": n, "stiffness": lb.stiffness(n), "frequency": w[a, n], **end(done[a, n]),
                      "lost_by_round_trip": done[a, n]["lost"], "detector_by_round_trip": done[a, n]["share"]}
               for name, n in (("flux", FLUX), ("firm", FIRM))}}
    finer = {name: end(done["finer", name]) for name in FINER}
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/sliding_neck_prereg.md",
            "by_mouth_angle": summary, "finer": finer, **judge(summary, finer)}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_sliding_neck_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("THE_NECK") else 1


if __name__ == "__main__":
    raise SystemExit(main())
