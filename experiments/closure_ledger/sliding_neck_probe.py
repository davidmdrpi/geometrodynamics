#!/usr/bin/env python
"""Do the light beams survive when the neck can slide in its support?

Protocol: docs/sliding_neck_prereg.md (S1-S5, gate G4). Results: docs/light_beams.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.sliding_neck_probe
"""

from __future__ import annotations

import json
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


def transfer(a: float, power: float, frequency: float = None, **options) -> dict:
    """The packet of the first test for M* round trips, or until the beams break up.

    They have broken up when they differ by half their energy after a round trip, or when the numbers overflow in it.
    """
    p = lb.plan(a, ratio=RATIO)
    action = p["b"] ** 2 * p["angle"] / 8
    p["frequency"] = frequency or p["frequency"]
    system = lb.SlidingNeck(p, action, power=power, **options)
    first, lost, share, difference, weight = system.energies(), [], [], [system.imbalance()], [system.weight()]
    last, broken = first, False
    for _ in range(round(p["contacts"])):
        try:
            with np.errstate(over="raise", invalid="raise"):
                system.round_trip()
        except FloatingPointError:
            broken = True
            break
        lost.append(1 - system.odd_action() / action)
        share.append(system.detector_energy() / p["frequency"] / action)
        difference.append(system.imbalance())
        weight.append(system.weight())
        last, broken = system.energies(), not difference[-1] < LIMITS["S1_difference"]
        if broken:
            break
    return dict(lost=lost, share=share, difference=max(difference), weight=max(weight), trips=len(lost), broken=broken,
                error=float((last["total"] - first["total"]) / (p["frequency"] * action)))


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
            work[a, "growth"] = ("growth", (a, SOFT), {})
        done = run(work)
    summary = {}
    for a in angles:
        p = lb.plan(a, ratio=RATIO)
        summary[str(a)] = {
            **{name: float(p[name]) for name in ("b", "gap", "energy", "weight", "angle", "contacts", "frequency")},
            "soft": {**done[a, "growth"], **{x: done[a, SOFT][x] for x in ("trips", "broken", "difference")}},
            "untuned": {"most_lost": max(done[a, "untuned"]["lost"]), "trips": done[a, "untuned"]["trips"]},
            **{name: {"power": n, "stiffness": lb.stiffness(n), "frequency": w[a, n], "trips": done[a, n]["trips"],
                      "broken": done[a, n]["broken"], "lost": done[a, n]["lost"][-1], "detector": done[a, n]["share"][-1],
                      "difference": done[a, n]["difference"], "weight": done[a, n]["weight"],
                      "energy_error": done[a, n]["error"], "lost_by_round_trip": done[a, n]["lost"]}
               for name, n in (("flux", FLUX), ("firm", FIRM))}}
    rows = list(summary.values())
    held = [r[name] for r in rows for name in ("flux", "firm")]
    lasted = [not x["broken"] for x in held]
    g4 = {name: abs(done["finer", name]["lost"][-1] - done[fine, FLUX]["lost"][-1]) for name in FINER}
    checks = [
        {"name": "G4_step_and_shells", "value": g4, "pass": max(g4.values()) < LIMITS["G4"]
         and all(done["finer", name]["trips"] == done[fine, FLUX]["trips"] for name in FINER)},
        {"name": "S1_beams_run_apart_if_the_neck_slides_easily",
         "value": [[r["soft"][x] for x in ("rate", "calculated", "trips")] for r in rows],
         "pass": all(abs(r["soft"]["rate"] / r["soft"]["calculated"] - 1) <= LIMITS["S1_rate"]
                     and r["soft"]["broken"] and r["soft"]["trips"] <= LIMITS["S1_trips"] for r in rows)},
        {"name": "S2_the_packet_loses_its_action_if_the_neck_resists", "value": [x["lost"] for x in held],
         "pass": all(lasted) and min(x["lost"] for x in held) >= LIMITS["S2"]},
        {"name": "S3_the_beams_stay_alike_and_light", "value": [[x["difference"], x["weight"]] for x in held],
         "pass": all(lasted) and all(x["difference"] <= LIMITS["S3_difference"] and x["weight"] <= LIMITS["S3_weight"]
                                     for x in held)},
        {"name": "S4_without_retuning_the_detector_is_out_of_step", "value": [r["untuned"]["most_lost"] for r in rows],
         "pass": max(r["untuned"]["most_lost"] for r in rows) <= LIMITS["S4"]},
        {"name": "S5_energy_balance", "value": [x["energy_error"] for x in held],
         "pass": max(abs(x["energy_error"]) for x in held) <= LIMITS["S5"]},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks[1:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not checks[0]["pass"] else
               "REGISTERED_PREDICTION_FAILED" if failed else "THE_NECK_MUST_RESIST_SLIDING_IN_THIS_MODEL")
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/sliding_neck_prereg.md",
            "by_mouth_angle": summary, "tests": checks, "failed_predictions": failed, "verdict_class": verdict}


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
