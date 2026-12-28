"""Registered test: does any small change of the closed space grow, if there is a vortex on each neck?

Protocol, fixed before the run: docs/vortex_shapes_prereg.md. Results: docs/vortex_shapes.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_shapes_probe
"""

from __future__ import annotations

import functools
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger import second_flux_vortex_probe as vortex
from experiments.closure_ledger.second_flux_probe import HERE, MIRRORS, PRODUCT, allowed, pair
from geometrodynamics.bulk import closed_shapes, two_flux_space

SPACES = {                      # b, q^2 / b^4, mass of the vortex field times b, share of the second flux
    "A": (0.07, 0.68, 3.5, 0.5436), "B": (0.12, 0.74, 5.0, 0.4166), "C": (0.16, 0.78, 2.4, 0.4132),
    "D": (0.10, 0.70, 3.0, 0.52),                                         # that of docs/vortex_push.md and later tests
    "E": (0.04, 0.66, 1.7, 0.7460), "F": (0.04, 0.66, 2.1, 0.6635),       # controls: a light field, a heavier one
    "G": (0.08, 0.75, 4.0, 0.4639), "H": (0.08, 0.75, 4.0, 0.3567)}       # above and below the window
MAIN, NEW = "ABCD", "ABC"
DEGREES = {name: range(9 if name in MAIN else 3 if name in "EF" else 2) for name in SPACES}
TURNS = {name: range(5 if name in MAIN else 3 if name in "EF" else 2) for name in SPACES}
WAYS = {"first": {"gauge": 1.0, "points": 40}, "second": {"gauge": 3.0, "points": 50}}
SLOWEST = {name: 0.001 if name in MAIN else 0.002 for name in SPACES}      # in units of 1 / (radius of the volume)
REACH = 12.0
TOP_MASS = 11.0                         # in the exact space the field sits on top of its potential, with this mass
LIMITS = {"G1": 1e-8, "G2": 1e-6, "G4": 1e-3, "G5": 5e-4, "P1": 0.03, "P2": 0.15, "P4_fall": 0.07, "P4_shift": 0.10,
          "P5": 0.01, "P6": 0.10}


class Space(vortex.Space):
    """That of the exploratory probe, with the second derivatives, which here follow from the field equations"""

    def fields(self, l):
        f = super().fields(np.asarray(l, float))
        n, w, r, R2 = f["dN"] / f["N"], f["dW"] / f["W"], f["dR"] / f["R"], f["R"] ** 2
        three, two, pull = f["H"] ** 2 / 4, f["B"] ** 2 / 4, (f["Lambda"] + f["U"]) / 2
        sn, cs, all_slopes = np.sin(f["chi"]), np.cos(f["chi"]), n + w + 3 * r
        return dict(f, ddN=-f["N"] * (n * (w + 3 * r) + pull - three - two),
                    ddW=-f["W"] * (pull - three + 3 * two + w * (n + 3 * r)) - f["g"] ** 2 / f["W"],
                    ddR=f["R"] * (2 / R2 - pull - three + two - f["wound"] * sn ** 2 / R2 - r * (n + w + 2 * r)),
                    ddchi=3 * sn * cs / R2 - f["dchi"] * all_slopes,
                    ddg=f["g"] / f["W"] ** 2 + f["dU"] - f["dg"] * all_slopes,
                    ddU=(f["ddU"], self.mass ** 2 * (f["g"] ** 2 - self.v ** 2) / (2 * self.v ** 2)))


def solve(b: float, flux: float, mass: float, share: float) -> dict:
    """The space at rest, from one with more of the second flux to this one. Raises ValueError if there is none."""
    near = None
    for start in (0.9, 0.8, 0.7, 0.6, 0.5, 0.4):
        if start > share + 0.02:
            near = Space(b, flux, start, mass, near, tip=3e-5)
    try:
        s = Space(b, flux, share, mass, near, tip=3e-5, tol=3e-8)
    except ValueError:              # on B and H rounding alone nearly reaches 3e-8, and on some processors it does
        s = Space(b, flux, share, mass, near, tip=3e-5, tol=1e-7)
    return dict(b=b, end=s.end, circle=float(s.fields([s.end])["W"][0]), fields=s.fields, vortex=True, solution=s)


@functools.lru_cache(None)
def space(name: str) -> dict:
    return exact_space() if name == "product" else solve(*SPACES[name])


def exact_space() -> dict:
    """R x S^2 x S^3 with the vortex field at zero. There only its potential energy acts on the space."""
    p, U, bend = two_flux_space.product_space(*PRODUCT), 1.0, -TOP_MASS ** 2 / 2

    def fields(l):
        f = two_flux_space.fields(p, l)
        one = np.ones_like(f["N"])
        return dict(f, **dict.fromkeys(("g", "dg", "ddg", "dU"), 0 * one), U=U * one, ddU=(bend * one, bend * one),
                    Lambda=f["Lambda"] - U)

    return dict(p, fields=fields, vortex=True)


def exact_rates(k: int, m: int, mirror: int) -> list:
    """What grows there: one change of the two radii, and harmonics of the field, with n on S^2 and k on S^3

    The two directions of the field turn once around the circle, so they have the momenta m + 1 and m - 1.
    """
    b, L = PRODUCT
    rates = [max(np.roots([1, 1 / L ** 2 + 2 / b ** 2, -4 / (b * L) ** 2]).real)] if (k, m, mirror) == (0, 0, 1) else []
    rates += [TOP_MASS ** 2 / 2 - n * (n + 1) / L ** 2 - k * (k + 2) / b ** 2
              for turn in (m + 1, m - 1) for n in range(abs(turn), 9) if mirror == (-1) ** (n + turn)]
    return sorted(math.sqrt(rate) for rate in rates if rate > 0)


def rest(name: str) -> dict:
    """The space at rest, its slow changes, the softest wave around the circle, and what one flat neck says about them"""
    b, flux, mass, share = SPACES[name]
    one = two_flux_space.two_numbers(flux, share)
    slow, between = two_flux_space.with_vortex(one, mass), two_flux_space.between_necks(flux, share)
    expected = {"Lambda": slow["Lambda"], "wound": slow["wound"], "rates": [pair(z) for z in slow["rates"]],
                "shift": between["shift"], "fall": between["fall"], "mass_times_circle": slow["x"] ** -0.5,
                "wave": two_flux_space.wave_around(slow["x"])}
    try:
        p = space(name)
    except ValueError:
        return {"found": False, "expected": expected}
    s, W = p["solution"], p["circle"]
    separate, missed = {}, []
    for mirror in MIRRORS:                                   # the two slow changes of all, and one of the opposite kind
        values = vortex.radial_changes(super(Space, s).fields, b, s.end, mirror, points=76)
        values = values[(np.abs(values) > 1e-6) & (np.abs(values) < 2.5 * b * b)]
        values = values[np.lexsort((values.imag, -np.round(values.real / b ** 2, 6)))]
        module = closed_shapes.true_changes(p, 0, 0, mirror, reach=1.7 * b, points=(46, 56))
        missed += [np.abs(module - z).min() / (b * b + abs(z)) if len(module) else math.inf for z in values]
        separate[str(mirror)] = [pair(z / b ** 2) for z in values]
    wave = closed_shapes.true_changes(p, 0, 1, 1, reach=1.5 / W)
    equation, relation = s.errors()
    return {"found": True, "Lambda": s.Lambda / b ** 2, "wound": (3 - s.wound) / b ** 2, "strength": s.v / b ** 2,
            "circle": W, "end": s.end, "lapse": s.lapse, "share": s.support()[0], "mass_times_circle": s.mass * W,
            "equation": equation, "relation": relation, "slow": separate, "missed": worst(missed),
            "wave": pair(wave[0] * W * W) if len(wave) else [math.nan, 0.0], "expected": expected}


def worst(misses) -> float:
    """The largest one, or nan if there is one that is not a number"""
    return float(np.max([0.0, *misses]))


def shapes(name: str, k: int, m: int, mirror: int, way: str) -> dict:
    slowest = 0.02 if name == "product" else SLOWEST[name]  # there the error of a triple zero is up to 0.005
    out = closed_shapes.growing(space(name), k, m, mirror, least=slowest, reach=REACH, **WAYS[way])
    return {"grow": [[two_J, *pair(q)] for two_J, q in out["shapes"]], "false": out["false"],
            "unmatched": out["unmatched"]}


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    """All that the protocol asks for"""
    work = {("rest", name): ("rest", (name,)) for name in SPACES}
    wanted = [(name, k, m) for name in SPACES for k in DEGREES[name] for m in TURNS[name]]
    for name, k, m in wanted + [("product", k, m) for k in range(3) for m in range(3)]:
        for mirror in MIRRORS:
            for way in WAYS:
                work["shapes", name, str(k), str(m), str(mirror), way] = ("shapes", (name, k, m, mirror, way))
    return work


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive. A partial run gets no verdict."""
    differs = sorted(" ".join(name) for name in set(jobs()) ^ set(done))
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    plans = {name: done["rest", name] for name in SPACES}
    exist = all(p["found"] for p in plans.values())
    scans = {(x[1], int(x[2]), int(x[3]), int(x[4]), x[5]): y for x, y in done.items() if x[0] == "shapes"}

    def near(a, b, limit):                                   # false for anything that is not a number
        return abs(a - b) <= limit

    def same(x, y):
        x, y = (sorted(z, key=lambda a: (a[0], round(a[1], 4), a[2])) for z in (x, y))
        return len(x) == len(y) and all(a[0] == b[0] and near(complex(*a[1:]), complex(*b[1:]),
                                                              LIMITS["G4"] * (1 + abs(complex(*a[1:]))))
                                        for a, b in zip(x, y))

    def grown(name, rule=lambda k, m, mirror: True):
        """Places with growth in one space, with the squared rates there over b^2"""
        return {place[1:4]: [complex(*q[1:]) ** 2 / SPACES[name][0] ** 2 for q in x["grow"]]
                for place, x in scans.items()
                if place[0] == name and place[4] == "first" and x["grow"] and rule(*place[1:4])}

    def by_rule(name):
        """Those that BAM's rule allows, without or with half a turn of the circle"""
        return grown(name, lambda k, m, mirror: any(allowed(k, m, mirror, turn) for turn in (False, True)))

    def plain(places):
        return {" ".join(map(str, place)): [pair(z) for z in values] for place, values in places.items()}

    def slow(name, mirror):
        return [complex(*z) for z in plans[name]["slow"][str(mirror)]]

    exact = {place: sorted(q[1] for q in x["grow"]) for place, x in scans.items() if place[0] == "product"}
    known = {place: exact_rates(*place[1:4]) for place in exact}
    misses = [worst(abs(a - b) for a, b in zip(rates, known[place])) if len(rates) == len(known[place]) else math.inf
              for place, rates in exact.items()]
    misses += [abs(q[2]) for place, x in scans.items() if place[0] == "product" for q in x["grow"]]
    apart = [" ".join(map(str, place[:4])) for place in scans if place[4] == "first"
             and not same(scans[place]["grow"], scans[place[:4] + ("second",)]["grow"])]
    # what grows with k = 0 and m = 0 has to be the same in the separate derivation
    alone = {}
    if exist:
        for name in SPACES:
            for mirror in MIRRORS:
                one, two = grown(name).get((0, 0, mirror), []), slow(name, mirror)
                two = [z for z in two if np.sqrt(z).real * SPACES[name][0] > SLOWEST[name]]
                alone[f"{name} {mirror}"] = (worst(min(abs(a - b) for b in two) / (1 + abs(a)) for a in one)
                                             if len(one) == len(two) else math.inf)
    against = {name: [p["Lambda"] / p["expected"]["Lambda"] - 1, p["wound"] / p["expected"]["wound"] - 1]
               for name, p in plans.items() if p["found"]}
    swings, falls, shifts, waves, outside = {}, {}, {}, {}, {}
    if exist:
        for name in NEW:
            wish = sorted(math.sqrt(-z[0]) for z in plans[name]["expected"]["rates"])
            have = sorted(np.sqrt(-np.array(slow(name, 1), complex)), key=lambda w: w.real)
            swings[name] = [pair(a / b) for a, b in zip(have, wish)] if len(have) == 2 else []
        for name in MAIN:
            wish, places = plans[name]["expected"], grown(name)
            odd = slow(name, -1)
            falls[name] = [pair(z / wish["fall"]) for z in places.get((1, 0, 1), [])]
            shifts[name] = [z.real - wish["shift"] if abs(z.imag) < 1e-6 else math.nan for z in odd]
        waves = {name: [plans[name]["wave"][0], plans[name]["expected"]["wave"]] for name in "EF"}
        for name in "GH":
            have, wish = grown(name).get((0, 0, 1), []), [complex(*z) for z in plans[name]["expected"]["rates"]]
            wish = [z for z in wish if np.sqrt(z).real > 1e-6]
            outside[name] = [min(abs(z - w) / abs(w) for w in wish) for z in have] if len(have) == len(wish) else []

    def forbidden(name):
        """Four changes with k = 1 that belong together, and one with k = 0 if its squared rate is positive"""
        return {(1, 0, 1): 1, **({(0, 0, -1): 1} if plans[name]["expected"]["shift"] > 0 else {})}

    checks = [
        {"name": "G1_the_spaces_are_at_rest",
         "value": {name: [p["equation"], p["relation"]] if p["found"] else None for name, p in plans.items()},
         "pass": all(abs(p[x]) <= LIMITS["G1"] for p in plans.values() if p["found"]
                     for x in ("equation", "relation"))},
        {"name": "G2_the_exact_space_shows_what_has_to_grow", "value": worst(misses),
         "pass": all(near(x, 0, LIMITS["G2"]) for x in misses)},
        {"name": "G3_every_false_mode_is_found",
         "value": [sum(x["unmatched"] for x in scans.values()), sum(x["false"] for x in scans.values())],
         "pass": all(x["unmatched"] == 0 for x in scans.values())},
        {"name": "G4_two_grids_and_gauges_agree", "value": apart, "pass": not apart},
        {"name": "G5_a_separate_derivation_agrees",
         "value": {**{name: p["missed"] for name, p in plans.items() if p["found"]}, **alone},
         "pass": all(near(p["missed"], 0, LIMITS["G5"]) for p in plans.values() if p["found"])
                 and all(near(x, 0, LIMITS["G5"]) for x in alone.values())},
        {"name": "P1_the_spaces_exist", "value": against,
         "pass": exist and all(near(x, 0, LIMITS["P1"]) for y in against.values() for x in y)},
        {"name": "P2_the_two_slow_changes_only_swing", "value": swings,
         "pass": len(swings) == len(NEW) and all(
             len(x) == 2 and all(near(z[0], 1, LIMITS["P2"]) and near(z[1], 0, 1e-6) for z in x)
             for x in swings.values())},
        {"name": "P3_nothing_grows_that_bams_rule_allows", "value": {name: plain(by_rule(name)) for name in MAIN},
         "pass": exist and not any(by_rule(name) for name in MAIN)},
        {"name": "P4_without_the_rule_the_necks_fall_together",
         "value": {"fall": falls, "shift": shifts,
                   "places": {name: {" ".join(map(str, x)): len(y) for x, y in grown(name).items()} for name in MAIN}},
         "pass": exist and all(
             {x: len(y) for x, y in grown(name).items() if x not in by_rule(name)} == forbidden(name)
             and all(near(complex(*z), 1, LIMITS["P4_fall"]) for z in falls[name])
             and len(shifts[name]) == 1 and near(shifts[name][0], 0, LIMITS["P4_shift"]) for name in MAIN)},
        {"name": "P5_a_wave_around_the_circle_grows_for_a_light_field",
         "value": {"wave": waves, "by_rule": {name: plain(by_rule(name)) for name in "EF"}},
         "pass": exist and all(near(*x, LIMITS["P5"]) for x in waves.values())
                 and all(any(allowed(*place, turn) for place in by_rule("E")) for turn in (False, True))
                 and all(place[1] == 1 for place in by_rule("E")) and not by_rule("F")},
        {"name": "P6_outside_the_window_a_round_change_grows",
         "value": {"misses": outside, "by_rule": {name: plain(by_rule(name)) for name in "GH"}},
         "pass": exist and [len(outside[name]) for name in "GH"] == [1, 2]
                 and all(near(x, 0, LIMITS["P6"]) for y in outside.values() for x in y)
                 and all(set(by_rule(name)) == {(0, 0, 1)} for name in "GH")},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "NO_SMALL_CHANGE_THAT_BAMS_RULE_ALLOWS_GROWS_ON_THESE_SPACES")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values(), chunksize=4)))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/vortex_shapes_prereg.md",
            **judge(done), "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_vortex_shapes_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("NO_SMALL") else 1


if __name__ == "__main__":
    raise SystemExit(main())
