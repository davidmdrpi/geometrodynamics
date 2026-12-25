"""Registered test: does the exchange work on a neck of geometry alone, held open by a flux and without a brane?

Protocol, fixed before the run: docs/smooth_neck_prereg.md. Results: docs/smooth_neck.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.smooth_neck_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.bulk import neck_shapes, smooth_neck
from geometrodynamics.waves.flux_exchange import MovingNeck

HERE = Path(__file__).resolve().parent
NECKS = ((0.065, 0.44), (0.09, 0.58), (0.14, 0.72))                       # b and q^2 / b^4
PHASES = {"0": 0.0, "90": math.pi / 2}
SMALL, MIDDLE, LARGE = 0.01, 0.3, 1.0                                     # action of the packet over b^3
WRONG = 1.1
RUNS = {f"{name} {phase}": (size, angle, options) for name, size, options in (
    ("small", SMALL, {}), ("middle", MIDDLE, {}), ("large", LARGE, {}), ("wrong mass", SMALL, {"detuned": WRONG}))
    for phase, angle in PHASES.items()}
FINER = {"step": ({}, 0.01), "mesh": ({"cells": (12, 3, 12), "order": 12}, math.inf),
         "modes": ({"cells": (12, 3, 12), "order": 12, "waves": 64, "swings": 24, "forms": 48}, math.inf)}
DEGREES, TURNS, SLOWEST = range(10), range(5), 0.001
GRIDS = {"first": {}, "second": {"points": 60, "scale": 2.0, "turn": 0.3}}
CONTROLS = (0.28, 0.33333)                                                # too little flux: one growing shape
LIMITS = {"G1": 1e-8, "G2": 0.005, "G3": 0.01, "G4": 1e-6, "P1": 0.95, "P2_middle": 0.9, "P2_large": 0.8,
          "P3_detector": 0.05, "P3_waves": 0.9, "P4_share": 0.8, "P4_calculated": 0.02, "P5": 0.05}


def label(neck) -> str:
    return f"b={neck[0]} Q={neck[1]}"


def design(b: float, flux: float) -> dict:
    s = MovingNeck(b, flux)
    p, rest = s.neck, np.zeros(s.packet(1.0).size)
    n = len(s.swing)
    return {"mouth": p["mouth"], "circle": p["circle"], "light": p["light"], "equator": p["equator"],
            "lapse_at_the_neck": float(s.N[0]), "mass": s.mass, "detector_frequency": s.frequency,
            "waves": s.omega[:3].tolist(), "radius_swings": np.sqrt(s.swing[:2]).tolist(), "time": s.time,
            "round_trips": s.time / s.round_trip,
            "lapse_error": float(np.abs(s.calculated_lapse / s.N[:s.n] - 1).max()),
            "radius_error": abs(float(np.sum(s.tip * s.rates(0, rest)[n:2 * n] / s.swing))),
            "least_flux": smooth_neck.least_flux(b), "wider_static_necks": smooth_neck.barriers(p)}


def transfer(b: float, flux: float, size: float, phase: float, options: dict, *, check: bool = False,
             longest: float = math.inf) -> dict:
    """One packet, up to twice the calculated time. Actions are over J, energies over wJ."""
    s = MovingNeck(b, flux, **options)
    start, J = s.packet(size, phase), size * b ** 3
    run = s.run(start, 2 * s.time, longest)
    out = {"calculated": (np.array(s.actions(s.small_motion(start, s.time))) / J).tolist()}
    radius = np.exp(s.tip @ run.y[:len(s.swing)])
    out.update(radius=[float(radius.min()), float(radius.max())],
               energy_change=(s.energy(run.y[:, -1]) - s.energy(start)) / (s.frequency * J),
               opened_after=run.t[-1] / s.time if run.status == 1 else None)
    if run.status == 0:
        actions = np.array([s.actions(run.sol(x * s.time)) for x in np.arange(9) / 4]) / J
        out.update(by_quarter=actions.tolist(), at_the_time=actions[4].tolist(), at_twice_the_time=actions[8].tolist())
        if check:
            out["einstein"] = s.einstein(run, [x * s.time for x in (0.25, 0.5, 0.75, 1.0)])
    return out


def shapes(flux: float, k: int, m: int, grid: dict) -> dict:
    out = neck_shapes.growing(flux, k, m, least=SLOWEST, **grid)
    return {name: [[q.real, q.imag] for q in out[name]] for name in ("shapes", "coordinates")} | {
        "unmatched": out["unmatched"]}


def call(job):
    name, arguments, options = job
    return globals()[name](*arguments, **options)


def jobs() -> dict:
    """All that the protocol asks for"""
    work = {}
    for neck in NECKS:
        work["design", label(neck)] = ("design", neck, {})
        for name, (size, phase, options) in RUNS.items():
            work["run", label(neck), name] = ("transfer", (*neck, size, phase, options),
                                              {"check": name.startswith("large")})
    for name, (options, longest) in FINER.items():
        work["finer", name] = ("transfer", (*NECKS[0], LARGE, 0.0, options), {"longest": longest})
    for grid, options in GRIDS.items():
        for flux in CONTROLS:
            work["shapes", str(flux), grid, "0", "0"] = ("shapes", (flux, 0, 0, options), {})
        for _, flux in NECKS:
            for k in DEGREES:
                for m in TURNS:
                    work["shapes", str(flux), grid, str(k), str(m)] = ("shapes", (flux, k, m, options), {})
    return work


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive. A partial run gets no verdict."""
    differs = sorted(" ".join(name) for name in set(jobs()) ^ set(done))
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    necks = [label(neck) for neck in NECKS]
    plans = [done["design", neck] for neck in necks]

    def runs(kind):
        return [done["run", neck, f"{kind} {phase}"] for neck in necks for phase in PHASES]

    def share(x, when="at_the_time", which=0):
        return x[when][which] if x["opened_after"] is None else None

    def least(values, limit):
        return all(v is not None and v >= limit for v in values)

    small, middle, large, wrong = (runs(kind) for kind in ("small", "middle", "large", "wrong mass"))
    small_, middle_, large_, wrong_ = ([share(x) for x in kind] for kind in (small, middle, large, wrong))
    expected = [x["calculated"][0] for x in wrong]
    finer = {name: share(done["finer", name]) for name in FINER}
    change = {name: 0.0 if x is None and large_[0] is None else math.inf if None in (x, large_[0]) else
              abs(x - large_[0]) for name, x in finer.items()}
    back = [[share(x, "at_twice_the_time", i) for i in (0, 1)] for x in small]
    scans = {name[1:]: x for name, x in done.items() if name[0] == "shapes"}
    controls = [len(scans[str(flux), grid, "0", "0"]["shapes"]) for flux in CONTROLS for grid in GRIDS]
    counts = {flux: [len(x["shapes"]) for name, x in scans.items() if name[0] == flux]
              for flux in (str(neck[1]) for neck in NECKS)}
    left = [[x["einstein"][name] for name in ("circle", "sphere", "momentum", "energy")]
            for x in large if x["opened_after"] is None]
    energies = [x["energy_change"] for x in small + middle + large]
    radii = [[x["radius"][0] - 1, x["radius"][1] - 1] for x in small + middle + large]
    checks = [
        {"name": "G1_the_neck_is_at_rest", "value": [[p["lapse_error"], p["radius_error"]] for p in plans],
         "pass": all(p[name] < LIMITS["G1"] for p in plans for name in ("lapse_error", "radius_error"))},
        {"name": "G2_step_mesh_and_modes", "value": change,
         "pass": all(x < LIMITS["G2"] for x in change.values())},
        {"name": "G3_einsteins_equations_hold", "value": left,
         "pass": all(x < LIMITS["G3"] for row in left for x in row)},
        {"name": "G4_the_energy_is_constant", "value": energies, "pass": all(abs(x) < LIMITS["G4"] for x in energies)},
        {"name": "G5_the_count_of_shapes_sees_what_is_there",
         "value": {"growing with too little flux": controls, "unmatched": sum(x["unmatched"] for x in scans.values()),
                   "growing coordinates": sum(len(x["coordinates"]) for x in scans.values())},
         "pass": all(n == 1 for n in controls) and all(x["unmatched"] == 0 for x in scans.values())},
        {"name": "P1_the_detector_takes_a_small_packet", "value": small_, "pass": least(small_, LIMITS["P1"])},
        {"name": "P2_and_a_large_one", "value": [middle_, large_],
         "pass": least(middle_, LIMITS["P2_middle"]) and least(large_, LIMITS["P2_large"])},
        {"name": "P3_and_gives_it_back", "value": back,
         "pass": all(None not in x and x[0] <= LIMITS["P3_detector"] and x[1] >= LIMITS["P3_waves"] for x in back)},
        {"name": "P4_a_detector_with_the_wrong_mass_fails", "value": [[x, y] for x, y in zip(wrong_, expected)],
         "pass": all(x is not None and x <= LIMITS["P4_share"] and abs(x - y) <= LIMITS["P4_calculated"]
                     for x, y in zip(wrong_, expected))},
        {"name": "P5_the_radius_holds", "value": radii,
         "pass": all(x["opened_after"] is None for x in small + middle + large)
                 and all(abs(x) <= LIMITS["P5"] for row in radii for x in row)},
        {"name": "P6_no_shape_grows", "value": {flux: [len(n), sum(n)] for flux, n in counts.items()},
         "pass": all(n == 0 for row in counts.values() for n in row)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "THE_EXCHANGE_WORKS_ON_A_NECK_OF_GEOMETRY_ALONE_IN_THIS_MODEL")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values(), chunksize=2)))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/smooth_neck_prereg.md",
            **judge(done), "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_smooth_neck_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("THE_EXCHANGE") else 1


if __name__ == "__main__":
    raise SystemExit(main())
