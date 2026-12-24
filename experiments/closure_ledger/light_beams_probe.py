#!/usr/bin/env python
"""Can the neck carry charges that still work the flux detector? Their gravity is in the model.

Protocol: docs/light_beams_prereg.md (P1-P7, gates G1-G3).

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.light_beams_probe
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
from geometrodynamics.waves.antipodal_complex_structure import handle_spectrum

HERE = Path(__file__).resolve().parent
ANGLES = (0.18, 0.21, 0.24)
PHASES = (0.0, math.pi / 2)
RATIO = 5.0                                           # energy per charge at the crest
KK_MASS, KK_RATIO = math.sqrt(8 / 3), 40.0            # per charge, for Kaluza-Klein particles
RIPPLES, TRIPS = 12, 90                               # waves in the loop, round trips
FINER = {"half_step": {"dt": 0.01}, "twice_the_shells": {"shells": 192}, "bisected_mesh": {"refine": 2}}
LIMITS = {"G1": 1e-7, "G2": 1e-3, "G3": 0.005, "calculation": 0.02, "P1": 0.95, "P2": 0.13, "P3": 0.01,
          "P4": 0.4, "P5": 0.9, "P6_quarter": 0.6, "P6_half": 0.06, "P7_rate": 0.1, "P7_massless": 1.1}


def simulate(a: float, phase: float = 0.0, *, late: float = 0.0, refine: int = 1, scale: float = 1.0,
             weightless: bool = False, **options) -> dict:
    """One run over M* round trips, and what the calculation says. ``late`` is a part of a round trip."""
    p = lb.plan(a, ratio=RATIO, refine=refine, scale=scale, weightless=weightless)
    trips, action, delay = round(p["contacts"]), p["b"] ** 2 * p["angle"] / 8, late * p["period"]
    system = lb.LightBeams(p, action, phase, delay=delay, **options)
    first, share, lost, weight = system.energies(), [], [], [system.weight()]
    for _ in range(trips):
        system.round_trip()
        share.append(system.detector_energy() / p["frequency"] / action)
        lost.append(1 - system.odd_action() / action)
        weight.append(system.weight())
    return dict(share=np.array(share), calculated=lb.calculated_shares(p, trips, delay=delay)["share"],
                lost=lost[-1], weight=max(weight), first=first, last=system.energies())


def ripple(a: float, mass: float) -> dict:
    """Even beams with a small ripple and without charge, so that only gravity acts.

    Every shell is moved by ``size cos(k y)`` along its way. ``seen`` is the ripple's amplitude in the
    right-moving beam after each round trip, over ``size``.
    """
    p, size = lb.plan(a, ratio=KK_RATIO, mass=mass), 1e-6
    system = lb.LightBeams(p, shells=192, thickness=0.04)
    system.charge, system.still = 0 * system.charge, 0 * system.still
    k, right, start = RIPPLES * math.pi / p["L"], system.way > 0, system.way * system.X
    system.X += system.way * size * np.cos(k * start)
    seen = []
    for _ in range(TRIPS):
        system.round_trip()
        moved = (system.way * system.X - start)[right]
        seen.append(2 / size * abs(np.mean((moved - moved.mean()) * np.exp(-1j * k * start[right]))))
    half = TRIPS // 2
    return dict(seen=np.array(seen), calculated=lb.ripple_growth(p, k), contacts=p["contacts"],
                rate=float(np.polyfit(np.arange(half), np.log(seen[-half:]), 1)[0]))


def call(job):
    function, arguments, options = job
    return {"simulate": simulate, "ripple": ripple}[function](*arguments, **options)


def run_all(work: dict) -> dict:
    """All jobs on all processors, the smallest mouths first because they take longest."""
    order = sorted(work, key=lambda k: (work[k][0] != "simulate", work[k][1][0]))
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        return dict(zip(order, pool.map(call, [work[k] for k in order])))


def jobs(angles) -> dict:
    """Every run of the protocol. The refinements use the smallest angle."""
    out = {("finer", name): ("simulate", (min(angles),), change) for name, change in FINER.items()}
    for a in angles:
        for phase in PHASES:
            out["main", a, phase] = ("simulate", (a, phase), {})
        out["weightless", a] = ("simulate", (a,), {"weightless": True})
        for scale in (0.9, 1.1):
            out["energy", a, scale] = ("simulate", (a,), {"scale": scale})
        for late in (0.25, 0.5):
            out["late", a, late] = ("simulate", (a,), {"late": late})
        for mass in (KK_MASS, 0.0):
            out["ripple", a, mass] = ("ripple", (a, mass), {})
    return out


def gates(a: float) -> dict:
    """G1: the bare spectrum against ``handle_spectrum``. G2: two calculations of the waves' delay."""
    h, known, small, spectrum = lb.handle(a), handle_spectrum(a, 0, omega_max=12.0, refine=2), 1e-6, 0.0
    for parity in (-1, 1):
        reference = np.array([w for w, sign in known if sign == parity])
        spectrum = max(spectrum, float(np.max(np.abs(lb.waves(h, parity)["omega"][:len(reference)] / reference - 1))))
    bare, loaded = lb.waves(h, -1), lb.waves(h, -1, small)
    omega = bare["omega"][:5]
    X, P = lb.pull(h, {key: bare[key][:, :5] for key in ("phi", "slope")})
    E = 2 * h["s"] + lb.neutral_flux(a, h["s"], 2 * h["L"])                       # two even beams, u = 1
    shift = np.einsum("n,nii->i", E, X) / omega + np.einsum("n,nii->i", E, P) * omega
    delay = float(np.max(np.abs((loaded["omega"][:5] - omega) / small / shift - 1)))
    return {"spectrum": spectrum, "delay": delay}


def run_probe(angles=ANGLES) -> dict:
    done, checked = run_all(jobs(angles)), {a: gates(a) for a in angles}

    def error(run):
        return float(np.max(np.abs(run["share"] - run["calculated"])))

    def row(run):
        return {"best_share": float(run["share"].max()), "at_round_trip": int(run["share"].argmax()) + 1,
                "calculated_best": float(run["calculated"].max()), "largest_error": error(run)}
    summary = {}
    for a in angles:
        p, runs = lb.plan(a, ratio=RATIO), []
        for phase in PHASES:
            run = done["main", a, phase]
            change = {name: float(run["last"][name] - run["first"][name]) for name in run["last"]}
            runs.append({"phase": phase, "share": float(run["share"][-1]), "calculated": float(run["calculated"][-1]),
                         "largest_error": error(run), "lost": float(run["lost"]), "largest_weight": float(run["weight"]),
                         "gain": change["detector"],
                         "change_over_gain": {name: x / change["detector"] for name, x in change.items()}})
        heavy, light = done["ripple", a, KK_MASS], done["ripple", a, 0.0]
        summary[str(a)] = {
            **{name: float(p[name]) for name in ("b", "gap", "energy", "weight", "strain", "angle", "contacts",
                                                 "frequency", "period")},
            "main": runs, "share_by_round_trip": done["main", a, 0.0]["share"].tolist(),
            "weightless": row(done["weightless", a]),
            "energy": {str(x): row(done["energy", a, x]) for x in (0.9, 1.1)},
            "late": {str(x): row(done["late", a, x]) for x in (0.25, 0.5)},
            "ripple": {"rate": heavy["rate"], "calculated": heavy["calculated"], "contacts": heavy["contacts"],
                       "largest_without_mass": float(light["seen"].max())}}
    rows, fine = list(summary.values()), min(angles)
    main_runs = [run for r in rows for run in r["main"]]
    g1, g2 = (max(checked[a][name] for a in angles) for name in ("spectrum", "delay"))
    usual = done["main", fine, 0.0]["share"][-1]
    g3 = {name: abs(float(done["finer", name]["share"][-1] - usual)) for name in FINER}
    controls = {"P4": [r["weightless"] for r in rows], "P5": [x for r in rows for x in r["energy"].values()],
                "P6": [x for r in rows for x in r["late"].values()]}
    near = {name: max(x["largest_error"] for x in group) <= LIMITS["calculation"]
            for name, group in {"P1": main_runs, **controls}.items()}
    checks = [
        {"name": "G1_bare_spectrum", "value": g1, "pass": g1 < LIMITS["G1"]},
        {"name": "G2_two_ways_to_the_delay_of_the_waves", "value": g2, "pass": g2 < LIMITS["G2"]},
        {"name": "G3_step_shells_mesh", "value": g3, "pass": max(g3.values()) < LIMITS["G3"]},
        {"name": "P1_the_beams_transfer_the_action", "value": [[r["share"], r["largest_error"]] for r in main_runs],
         "pass": min(r["share"] for r in main_runs) >= LIMITS["P1"] and near["P1"]},
        {"name": "P2_the_beams_stay_light", "value": [r["largest_weight"] for r in main_runs],
         "pass": max(r["largest_weight"] for r in main_runs) <= LIMITS["P2"]},
        {"name": "P3_action_and_energy_balance",
         "value": [[r["lost"] - r["share"], r["change_over_gain"]["total"]] for r in main_runs],
         "pass": all(max(abs(r["lost"] - r["share"]), abs(r["change_over_gain"]["total"])) <= LIMITS["P3"]
                     for r in main_runs)},
        {"name": "P4_without_their_gravity_the_beams_lose_step",
         "value": [[x["best_share"], x["largest_error"]] for x in controls["P4"]],
         "pass": max(x["best_share"] for x in controls["P4"]) <= LIMITS["P4"] and near["P4"]},
        {"name": "P5_ten_per_cent_in_the_energy", "value": [[x["best_share"], x["largest_error"]] for x in controls["P5"]],
         "pass": min(x["best_share"] for x in controls["P5"]) >= LIMITS["P5"] and near["P5"]},
        {"name": "P6_a_packet_out_of_step", "value": [[x["best_share"], x["largest_error"]] for x in controls["P6"]],
         "pass": all(r["late"]["0.25"]["best_share"] <= LIMITS["P6_quarter"]
                     and r["late"]["0.5"]["best_share"] <= LIMITS["P6_half"] for r in rows) and near["P6"]},
        {"name": "P7_mass_makes_ripples_grow",
         "value": [[r["ripple"][name] for name in ("rate", "calculated", "largest_without_mass")] for r in rows],
         "pass": all(abs(r["ripple"]["rate"] / r["ripple"]["calculated"] - 1) <= LIMITS["P7_rate"]
                     and r["ripple"]["largest_without_mass"] <= LIMITS["P7_massless"] for r in rows)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks[3:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not all(c["pass"] for c in checks[:3]) else
               "REGISTERED_PREDICTION_FAILED" if failed else "LIGHT_BEAMS_TRANSFER_THE_ACTION_IN_THIS_MODEL")
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/light_beams_prereg.md",
            "by_mouth_angle": summary, "tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_light_beams_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("LIGHT_BEAMS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
