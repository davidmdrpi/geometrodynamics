#!/usr/bin/env python
"""Does the exchange work on a neck whose support follows from an action, with everything free to move?

Protocol: docs/neck_support_prereg.md (P1-P7, G1, G2). Results: docs/neck_support.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_support_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.bulk import neck_support as ns
from geometrodynamics.bulk.focus_action_admission import EllisGhost
from geometrodynamics.waves import mirror_neck as mn

HERE = Path(__file__).resolve().parent
NECKS = ((0.42, 1.0), (0.44, 0.8), (0.47, 1.2))       # flux q^2 / b^4 and light u / b^2
RATIO = 6.0                                           # energy per charge at the crest of a beam
SMALL, LARGE = 0.01, 0.3                              # the packet's action over b^3
WEAK_FLUX, NUDGE = 0.28, 1e-4                         # P6: too little flux, and the first push of the radius over b
KICK, KICK_TRIPS = 0.01, 8                            # a larger push at the proper flux
FINER = {"half_step": {"dt": 0.015}, "twice_the_shells": {"shells": 128, "width": 0.08},
         "finer_mesh": {"cells": (12, 8)}, "other_layer": {"layer": 0.6}}
SHAPES = {"antipodal": (3, 5, 7), "mirror": range(2, 10), "vector": range(2, 7)}
RUNS = ("small", "small_other_phase", "late", "large", "large_not_weighed", "weak_flux")      # judged for every neck
SOUND2, ENDS = (0.01, 0.1, 0.5, 1.0), (6.0, 20.0)     # speed of sound squared, and proper distances over b
LIMITS = {"G1_speed": 1e-9, "G1_force": 1e-5, "G2": 0.005, "P1": 0.95, "P2_radius": 0.005, "P2_energy": 0.25,
          "P3_action": 0.01, "P3_energy": 0.01, "P4": 0.25, "P5_weighed": 0.9, "P5_not_weighed": 0.98, "P6": 0.1,
          "P7": 0.01}


def design(flux: float, light: float) -> dict:
    """The neck, and what is calculated for it without following any motion."""
    p = mn.plan(flux, light, RATIO)
    n, E, trips = p["inside"], 2 * p["u"] * p["x"], round(p["contacts"])
    _, by_E, by_mouth, by_y, _, _ = mn.gravity_inside(p, E[:n], E[n], 0.0, 0.0, 0 * p["R"])
    speed = np.cumsum(by_E[::-1])[::-1] + by_mouth
    out = {name: float(p[name]) for name in ("b", "mouth", "equator", "period", "frequency", "contacts")}
    swing2, drag = p["radius_motion"]
    out.update(trips=trips, swing2=float(swing2), drag=float(drag), speed_error=float(np.max(np.abs(speed - 1))),
               force=float(abs(by_y)), calculated=float(mn.calculated_shares(p, trips)[-1]))
    for name, part in (("quarter_late", 0.25), ("half_late", 0.5)):
        out["calculated_" + name] = float(mn.calculated_shares(p, trips, delay=part * p["period"])[-1])
    return out


def other_size(flux: float, light: float, b: float, trips: int) -> float:
    """Best share that is calculated for a neck of another radius, with the detector tuned to it."""
    p = mn.plan(flux, light, RATIO, b=b)
    return float(np.max(mn.calculated_shares(p, trips)))


def transfer(flux: float, light: float, given: dict, size: float, phase: float = 0.0, late: float = 0.0, *,
             cells=mn.CELLS, layer: float = 0.95, **options) -> dict:
    """A packet for M* round trips. ``late`` is in round trips.

    If the radius changes by more than ``mn.LOST`` b, the run ends. Then ``left_after`` is the number of full round
    trips before that, and ``lost`` says by how much the radius had changed and when. Without a full round trip there
    is no share. Numerical errors are not caught, so they end the probe without a verdict.
    """
    p = mn.plan(flux, light, RATIO, b=given["b"], tuned=False, cells=cells, layer=layer)
    p["frequency"] = given["frequency"]
    s = mn.MirrorNeck(p, size * p["b"] ** 3, phase, delay=late * p["period"], **options)
    first, share, waves, radius, uneven, left, lost = s.energies(), [], [], 0.0, 0.0, None, {}
    for n in range(given["trips"]):
        try:
            radius = max(radius, s.round_trip())
        except mn.RadiusLost as crossing:
            left, lost = n, {"lost": {"change_over_b": crossing.change, "round_trips": crossing.time / p["period"]}}
            break
        share.append(float(s.detector_action() / s.action))
        waves.append(float(s.wave_action() / s.action))
        uneven = max(uneven, s.unevenness())
    out = dict(share=share[-1] if share else None, waves=waves[-1] if waves else None, best=max(share, default=None),
               radius=radius, uneven=uneven, left_after=left, share_by_trip=share, **lost)
    if left is None:
        last = s.energies()
        out["change"] = {name: float((last[name] - first[name]) / (s.w * s.action)) for name in first}
    return out


def nudged(flux: float, light: float, b: float) -> dict:
    """Growth of a small push of the radius, without charges, and the calculated rate."""
    p = mn.plan(flux, light, RATIO, b=b, tuned=False)
    s = mn.MirrorNeck(p, modes=2, charged=False, kick=NUDGE)
    swing2, drag = p["radius_motion"]
    time, moved = [], []
    while (not moved or moved[-1] < 0.03) and len(time) < 6 * s.steps:
        s.step()
        time.append(len(time) * s.h)
        moved.append(abs(s.y) / b)
    time, moved = np.array(time), np.array(moved)
    fit = (moved > 5 * NUDGE) & (moved < 0.02)
    return dict(calculated=float(-drag / 2 + math.sqrt(drag ** 2 / 4 - swing2)) if swing2 < 0 else 0.0,
                rate=float(np.polyfit(time[fit], np.log(moved[fit]), 1)[0]) if fit.sum() > 5 else 0.0)


def kicked(flux: float, light: float, b: float) -> list:
    """Largest change of the radius over the kick, in every round trip after the first half swing."""
    s = mn.MirrorNeck(mn.plan(flux, light, RATIO, b=b, tuned=False), modes=2, charged=False, kick=KICK)
    return [float(s.round_trip() / KICK) for _ in range(KICK_TRIPS)]


def shapes(flux: float, index: int, kind: str) -> dict:
    out = {"growing": ns.growing_modes(flux, index, kind)}
    if kind == "antipodal":
        s = ns.bending_mode(flux, index)
        out.update(rate=s.real, frequency=s.imag)
    return out


def supports_of_a_passage() -> dict:
    """k of light_beams.md for supports that follow from an action. The neck stays together only for k > 1."""
    fluid = {str(c): [ns.push_over_pull(ns.fluid_response(c, end)["lag"]) for end in ENDS] for c in SOUND2}
    return {"ghost_scalar": ns.push_over_pull(ns.scalar_lag()), "ghost_scalar_radius": EllisGhost().radial_mode(),
            "fluid_and_flux_by_sound2": fluid, "fluid_flow_at_centre": ns.fluid_response(1.0)["at_centre"],
            "growth_per_round_trip_with_the_beams_of_the_second_test": {
                "ghost_scalar": math.exp(math.pi * ns.runaway(ns.scalar_lag(), 3.3)),
                "fluid_sound2_1": math.exp(math.pi * ns.runaway(ns.fluid_response(1.0)["lag"], 3.3))},
            "brane_and_flux_lag": {str(flux): ns.brane_lag(flux) for flux, _ in NECKS}}


def call(job):
    function, arguments, options = job
    return globals()[function](*arguments, **options)


def label(neck) -> str:
    return f"flux {neck[0]} light {neck[1]}"


def not_as_registered(by_neck: dict, finer: dict, counted: dict) -> list:
    """What the protocol asks for and these numbers lack, and what they have that it does not ask for."""
    asked = {("neck", label(neck), run) for neck in NECKS for run in RUNS} | {("finer", name) for name in FINER} | {
        ("shape", str(flux), kind, str(k)) for flux, _ in NECKS for kind, indices in SHAPES.items() for k in indices}
    given = {("neck", neck, run) for neck, row in by_neck.items() for run in RUNS if run in row} | {
        ("finer", name) for name in finer} | {("shape", flux, kind, k) for flux, by_kind in counted.items()
                                              for kind, by_index in by_kind.items() for k in by_index}
    return sorted(" ".join(x) for x in asked ^ given)


def judge(by_neck: dict, finer: dict, counted: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive. A partial run gets no verdict."""
    differs = not_as_registered(by_neck, finer, counted)
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    rows, neck_a = [by_neck[label(neck)] for neck in NECKS], by_neck[label(NECKS[0])]
    small = [r[name] for r in rows for name in ("small", "small_other_phase")]
    stayed = all(x["left_after"] is None for x in small)
    change = {name: abs(x["share"] - neck_a["small"]["share"]) if x["left_after"] is None else math.inf
              for name, x in finer.items()}
    expected = {"antipodal": 2, "mirror": 0, "vector": 0}
    counts = [(kind, x["growing"]) for by_kind in counted.values() for kind, by_index in by_kind.items()
              for x in by_index.values()]
    checks = [
        {"name": "G1_the_neck_is_at_rest", "value": [[r["speed_error"], r["force"]] for r in rows],
         "pass": all(r["speed_error"] < LIMITS["G1_speed"] and r["force"] < LIMITS["G1_force"] for r in rows)},
        {"name": "G2_step_shells_mesh_and_layer", "value": change,
         "pass": all(x < LIMITS["G2"] for x in change.values())},
        {"name": "P1_the_detector_takes_the_packet", "value": [x["share"] for x in small],
         "pass": stayed and all(x["share"] >= LIMITS["P1"] for x in small)},
        {"name": "P2_the_neck_and_the_beams_hold", "value": [[x["radius"], x["uneven"]] for x in small],
         "pass": stayed and all(x["radius"] <= LIMITS["P2_radius"] and x["uneven"] <= LIMITS["P2_energy"]
                                for x in small)},
        {"name": "P3_action_and_energy_add_up",
         "value": [[x["share"] + x["waves"] - 1, x["change"]["total"]] for x in small if "change" in x],
         "pass": stayed and all(abs(x["share"] + x["waves"] - 1) <= LIMITS["P3_action"]
                                and abs(x["change"]["total"]) <= LIMITS["P3_energy"] for x in small)},
        {"name": "P4_a_packet_half_a_round_trip_late_fails", "value": [r["late"]["share"] for r in rows],
         "pass": all(r["late"]["left_after"] is None and r["late"]["share"] <= LIMITS["P4"] for r in rows)},
        {"name": "P5_only_the_weight_of_the_field_limits_the_packet",
         "value": [[r["large"]["share"], r["large_not_weighed"]["share"]] for r in rows],
         "pass": all(r["large"]["share_by_trip"] and r["large"]["share"] <= LIMITS["P5_weighed"]
                     and r["large_not_weighed"]["left_after"] is None
                     and r["large_not_weighed"]["share"] >= LIMITS["P5_not_weighed"] for r in rows)},
        {"name": "P6_with_too_little_flux_the_radius_runs_away",
         "value": [[r["weak_flux"]["rate"], r["weak_flux"]["calculated"]] for r in rows],
         "pass": all(r["weak_flux"]["calculated"] > 0
                     and abs(r["weak_flux"]["rate"] / r["weak_flux"]["calculated"] - 1) <= LIMITS["P6"] for r in rows)},
        {"name": "P7_only_the_antipodal_neck_has_growing_shapes",
         "value": {kind: [round(n, 6) for k, n in counts if k == kind] for kind in expected},
         "pass": all(abs(n - expected[kind]) <= LIMITS["P7"] for kind, n in counts)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "THE_EXCHANGE_WORKS_ON_A_MIRROR_NECK_IN_THIS_MODEL")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe(necks=NECKS, kinds=SHAPES) -> dict:
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        def run(work):
            return dict(zip(work, pool.map(call, work.values())))
        given = run({neck: ("design", neck, {}) for neck in necks})
        first = NECKS[0] if NECKS[0] in given else necks[0]               # G2 is about neck A
        work = {("finer", name): ("transfer", (*first, given[first], SMALL), change)
                for name, change in FINER.items()}
        for neck in necks:
            g = given[neck]
            work.update({
                (neck, "small"): ("transfer", (*neck, g, SMALL), {}),
                (neck, "small_other_phase"): ("transfer", (*neck, g, SMALL, math.pi / 2), {}),
                (neck, "late"): ("transfer", (*neck, g, SMALL, 0.0, 0.5), {}),
                (neck, "large"): ("transfer", (*neck, g, LARGE), {}),
                (neck, "large_not_weighed"): ("transfer", (*neck, g, LARGE), {"weigh": False}),
                (neck, "weak_flux"): ("nudged", (WEAK_FLUX, neck[1], g["b"]), {}),
                (neck, "kicked"): ("kicked", (*neck, g["b"]), {}),
                (neck, "calculated_10_percent_wider"): ("other_size", (*neck, 1.1 * g["b"], g["trips"]), {}),
                (neck, "calculated_10_percent_narrower"): ("other_size", (*neck, 0.9 * g["b"], g["trips"]), {})})
            work.update({("shape", neck[0], kind, k): ("shapes", (neck[0], k, kind), {})
                         for kind in kinds for k in kinds[kind]})
        work["supports"] = ("supports_of_a_passage", (), {})
        done = run(work)
    by_neck = {label(neck): {
        **given[neck], **{name: value for (n, name), value in ((k, v) for k, v in done.items() if k[0] == neck)}}
        for neck in necks}
    counted = {str(neck[0]): {kind: {str(k): done["shape", neck[0], kind, k] for k in kinds[kind]} for kind in kinds}
               for neck in necks}
    finer = {name: done["finer", name] for name in FINER}
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/neck_support_prereg.md",
            "by_neck": by_neck, "finer": finer, "shapes": counted, "supports_of_a_passage": done["supports"],
            **judge(by_neck, finer, counted)}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_neck_support_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("THE_EXCHANGE") else 1


if __name__ == "__main__":
    raise SystemExit(main())
