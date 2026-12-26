"""Registered test: do two magnetic fluxes hold a closed space with two necks, and which of its small changes grow?

Protocol, fixed before the run: docs/second_flux_prereg.md. Results: docs/second_flux.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_probe
"""

from __future__ import annotations

import functools
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.bulk import closed_shapes, two_flux_space

HERE = Path(__file__).resolve().parent
NECKS = {"A": (0.06, 0.62), "B": (0.085, 0.74), "C": (0.13, 0.67)}         # b and q^2 / b^4
TOO_LITTLE = (0.085, 0.40)                                                # control: the neck's radius should run away
PRODUCT = (0.25, 0.5)                                                     # control: radii of S^3 and S^2, exactly known
DEGREES, TURNS, MIRRORS = range(9), range(5), (1, -1)
WAYS = {"first": {"gauge": 1.0, "points": 36}, "second": {"gauge": 3.0, "points": 46}}
SLOWEST, REACH = 0.01, 12.0                                               # in units of 1 / (radius of the volume)
LIMITS = {"G1": 1e-8, "G2": 1e-6, "G4": 1e-3, "P1": (0.08, 0.03, 0.03), "P4_circle": 3.0, "P4_neck": 0.5,
          "P5_rate": 0.06, "P5_circle": 0.15, "P6": 0.2}


@functools.lru_cache(None)
def space(name: str) -> dict:
    if name == "product":
        return two_flux_space.product_space(*PRODUCT)
    return two_flux_space.static_space(*(TOO_LITTLE if name == "too little" else NECKS[name]))


def pair(z) -> list:
    return [float(np.real(z)), float(np.imag(z))]


def rest(b: float, flux: float) -> dict:
    """The space at rest, what moves slowly in it, and what one neck in flat space says about this"""
    try:
        p = two_flux_space.static_space(b, flux)
    except ValueError:
        return {"found": False}
    one = two_flux_space.two_numbers(flux)
    rates, circles = two_flux_space.slow_motion(one["Lambda"], one["firmness"])
    return {"found": True, **{name: float(p[name]) for name in ("second", "Lambda", "wound", "chi", "end", "circle",
                                                                "lapse", "misfit")},
            **two_flux_space.checks(p),
            "slow": [{name: pair(x[name]) for name in x} for x in closed_shapes.what_moves(p, points=40)],
            "one_neck": {name: float(x) for name, x in one.items()},
            "expected": [{"rate2": pair(rate * b * b), "circle": pair(circle)} for rate, circle in zip(rates, circles)]}


def shapes(name: str, k: int, m: int, mirror: int, way: str) -> dict:
    slowest = 0.02 if name == "product" else SLOWEST        # there the error of a triple zero is up to 0.005
    out = closed_shapes.growing(space(name), k, m, mirror, least=slowest, reach=REACH, **WAYS[way])
    return {"grow": [[two_J, *pair(q)] for two_J, q in out["shapes"]], "false": out["false"],
            "unmatched": out["unmatched"]}


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    """All that the protocol asks for"""
    work = {("rest", name): ("rest", neck) for name, neck in NECKS.items()}
    wanted = [(name, k, m) for name in NECKS for k in DEGREES for m in TURNS]
    wanted += [("too little", k, 0) for k in range(2)] + [("product", k, m) for k in range(5) for m in range(3)]
    for name, k, m in wanted:
        for mirror in MIRRORS:
            for way in WAYS:
                work["shapes", name, str(k), str(m), str(mirror), way] = ("shapes", (name, k, m, mirror, way))
    return work


def allowed(k: int, m: int, mirror: int, half_turn: bool) -> bool:
    """Does BAM's antipodal map allow this change?"""
    return mirror == (-1) ** (k + m if half_turn else k)


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive. A partial run gets no verdict."""
    differs = sorted(" ".join(name) for name in set(jobs()) ^ set(done))
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    plans = {name: done["rest", name] for name in NECKS}
    found = all(p["found"] for p in plans.values())
    scans = {(x[1], int(x[2]), int(x[3]), int(x[4]), x[5]): y for x, y in done.items() if x[0] == "shapes"}
    growth = {place: x["grow"] for place, x in scans.items() if x["grow"]}

    def near(a, b, limit):                                 # false for anything that is not a number
        return abs(a - b) <= limit

    def same(x, y):
        x, y = (sorted(z, key=lambda a: (a[0], round(a[1], 4), a[2])) for z in (x, y))
        return len(x) == len(y) and all(a[0] == b[0] and near(complex(*a[1:]), complex(*b[1:]),
                                                              LIMITS["G4"] * (1 + abs(complex(*a[1:]))))
                                        for a, b in zip(x, y))

    def grown(name, rule=None):
        """Places with growth on one neck, with the number of growing changes there"""
        return {place[1:4]: len(x) for place, x in growth.items() if place[0] == name and place[4] == "first"
                and (rule is None or rule(*place[1:4]))}

    b, L = PRODUCT
    exact = math.sqrt(max(np.roots([1, 1 / L ** 2 + 2 / b ** 2, -4 / (b * L) ** 2]).real))
    control = {place[1:]: x for place, x in growth.items() if place[0] == "product"}
    apart = [" ".join(map(str, place[:4])) for place in scans if place[4] == "first"
             and not same(scans[place]["grow"], scans[place[:4] + ("second",)]["grow"])]
    volume = {name: scans[name, 0, 0, 1, "first"]["grow"] for name in NECKS}
    against = {}                                             # second flux, Lambda and 3 - wound, from one flat neck
    for name, p in plans.items():
        if p["found"]:
            one, b2 = p["one_neck"], NECKS[name][0] ** 2
            against[name] = [p["second"] / one["second"] - 1, p["Lambda"] / b2 / one["Lambda"] - 1,
                             (3 - p["wound"]) / b2 / one["Lambda"] - 1]
    slow, fits = {}, {}
    for name, p in plans.items():
        if p["found"] and p["slow"]:
            first, wish = p["slow"][0], p["expected"][0]
            slow[name] = {"rate2": first["rate2"], "circle": first["circle"], "neck": first["neck"]}
            rate = max(first["rate2"][0], 0) / wish["rate2"][0]
            fits[name] = [math.sqrt(rate) - 1 if rate >= 0 else math.nan, first["circle"][0] / wish["circle"][0] - 1]

    def real(z):
        return abs(z[1]) <= 1e-6 * (1 + abs(z[0]))

    forbidden = {(0, 0, -1): 1, (1, 0, 1): 1}
    runaway = [x[1] * TOO_LITTLE[0] for x in scans["too little", 0, 0, 1, "first"]["grow"]]
    checks = [
        {"name": "G1_the_spaces_are_at_rest",
         "value": {name: [p["equation"], p["relation"]] if p["found"] else None for name, p in plans.items()},
         "pass": all(abs(p[x]) <= LIMITS["G1"] for p in plans.values() if p["found"]
                     for x in ("equation", "relation"))},
        {"name": "G2_the_exact_space_shows_its_one_growing_change",
         "value": {"exact": exact, "found": {" ".join(map(str, place)): x for place, x in control.items()}},
         "pass": set(control) == {(0, 0, 1, way) for way in WAYS}
                 and all(len(x) == 1 and near(complex(*x[0][1:]), exact, LIMITS["G2"]) for x in control.values())},
        {"name": "G3_every_false_mode_is_found",
         "value": [sum(x["unmatched"] for x in scans.values()), sum(x["false"] for x in scans.values())],
         "pass": all(x["unmatched"] == 0 for x in scans.values())},
        {"name": "G4_two_grids_and_gauges_agree", "value": apart, "pass": not apart},
        {"name": "P1_two_fluxes_hold_the_necks", "value": against,
         "pass": found and all(abs(x) <= limit for y in against.values() for x, limit in zip(y, LIMITS["P1"]))},
        {"name": "P2_bams_rule_leaves_one_growing_change",
         "value": {name: [{" ".join(map(str, place)): n for place, n in
                           grown(name, lambda k, m, s: allowed(k, m, s, turn)).items()} for turn in (False, True)]
                   for name in NECKS},
         "pass": all(grown(name, lambda k, m, s: allowed(k, m, s, turn)) == {(0, 0, 1): 1}
                     for name in NECKS for turn in (False, True))},
        {"name": "P3_without_the_rule_five_more_grow",
         "value": {name: {" ".join(map(str, place)): n for place, n in
                          grown(name, lambda k, m, s: not allowed(k, m, s, False)).items()} for name in NECKS},
         "pass": all(grown(name, lambda k, m, s: not allowed(k, m, s, False)) == forbidden for name in NECKS)},
        {"name": "P4_what_grows_is_the_circle", "value": slow,
         "pass": len(slow) == len(NECKS) and all(
             real(x["rate2"]) and x["rate2"][0] > 0 and x["circle"][0] >= LIMITS["P4_circle"]
             and abs(x["neck"][0]) <= LIMITS["P4_neck"] * x["circle"][0]
             and any(near(q[1] ** 2, x["rate2"][0], 1e-3 * x["rate2"][0]) for q in volume[name])
             for name, x in slow.items())},
        {"name": "P5_one_neck_in_flat_space_tells_it", "value": fits,
         "pass": len(fits) == len(NECKS) and all(abs(x[0]) <= LIMITS["P5_rate"] and abs(x[1]) <= LIMITS["P5_circle"]
                                                 for x in fits.values())},
        {"name": "P6_with_too_little_flux_the_neck_runs_away", "value": runaway,
         "pass": any(x >= LIMITS["P6"] for x in runaway)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "TWO_FLUXES_HOLD_THE_NECKS_BUT_NOTHING_HOLDS_THE_CIRCLE_IN_THIS_MODEL")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values(), chunksize=2)))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/second_flux_prereg.md",
            **judge(done), "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_second_flux_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("TWO_FLUXES") else 1


if __name__ == "__main__":
    raise SystemExit(main())
