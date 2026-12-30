"""Registered test: does a closed space hold a wave packet if its two magnetic fluxes are set for this packet?

Protocol, fixed before the run: docs/loaded_space_prereg.md. Results: docs/loaded_space.md. It takes about 15 minutes
on four cores.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_probe
"""

from __future__ import annotations

import functools
import json
import math
import os
import re
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger.second_flux_probe import HERE, MIRRORS, allowed, pair
from experiments.closure_ledger.vortex_shapes_probe import REACH, WAYS, solve
from experiments.incoming_neck import launch, probe as incoming
from geometrodynamics.bulk import closed_shapes
from geometrodynamics.waves import vortex_packet
from geometrodynamics.waves.loaded_space import COLUMNS, Loaded, follow
from geometrodynamics.waves.vortex_energy import Coordinate
from geometrodynamics.waves.vortex_packet import Modes

SPACES = {                      # b, q^2 / b^4, mass of the vortex field times b, share of the second flux
    "old": (0.10, 0.70, 3.0, 0.52),                                  # that of docs/vortex_packet.md and later tests
    "A": (0.10, 0.72, 3.0, 0.4881), "B": (0.10, 0.78, 3.0, 0.4144), "C": (0.10, 0.83, 3.0, 0.3328),
    "D": (0.10, 0.76, 4.0, 0.4038), "E": (0.15, 0.77, 3.0, 0.4298), "F": (0.07, 0.77, 3.0, 0.4046)}
# From the calculation at rest, all in units of b^3: the smallest and the largest packet, the one of the main test, and
# how much more action the packet has in the other state at rest with the same two fluxes
REST = {"old": (0.0, 0.1133, 0.057, 5.460e-4),
        "A": (0.0, 0.1594, 0.080, 6.997e-4), "B": (0.0598, 0.3376, 0.199, 5.713e-4),
        "C": (0.0239, 0.2642, 0.144, 1.1405e-3), "D": (0.0, 0.2114, 0.106, 1.5523e-3),
        "E": (0.0474, 0.2222, 0.135, 2.352e-4), "F": (0.0, 0.2542, 0.127, 3.335e-3)}
NEW, OPEN, WEAK = "ABCDEF", "BCE", "ABCDE"        # never run with a packet, grow by themselves, allow a weak launch
GRIDS = ((40, 0.20), (48, 0.15))                                                       # points and time step
LONG, LOST = 100, 0.2                             # exchange times, and the change of ln(circle) that ends a run
OFFSETS = ((1.5, 1), (1.5, -1), (0.25, 1), (0.25, -1), (-0.25, 1), (-0.25, -1))    # in units of the last number, sign
DEGREES, TURNS, SOFT = range(9), range(5), (6, 3, 1.5)
LIMITS = {"G1": 1e-7, "G2_range": 0.002, "G2_rim": 0.01, "G3_circle": 0.002, "G3_detector": 0.01, "G3_end": 0.05,
          "G4": 1e-5, "P1_circle": 0.05, "P1_full": 0.9, "P1_empty": 0.1, "P5": 5}


@functools.lru_cache(None)
def shape(name: str) -> dict:
    b, flux, mass, share = SPACES[name]
    return solve(b, flux, mass, share)


def space(name: str) -> dict:
    """The empty space with the names that the evolution uses, and the mass of the packet's second field.

    That mass is tuned to the mass of the wave, so the cache has to know the one that is in use now"""
    return tuned(name, vortex_packet.MU)


@functools.lru_cache(None)
def tuned(name: str, square: float) -> dict:
    """``space`` for a wave whose squared mass is ``square``, which has to be the one in use"""
    p, s = shape(name), shape(name)["solution"]

    def fields(l):
        f = p["fields"](l)
        return dict(f, ddU=f["ddU"][0])
    q = dict(p, fields=fields, q2=s.q2, mass=s.mass, vev=s.v, lapse=s.lapse, analytic_axis=True)
    return dict(q, mass_vector=Modes(q, 40).mass)


def rest(name: str, points: int = 56) -> dict:
    """Everything that the predictions use, without any evolution"""
    p, cube, (low, high, load, _) = space(name), SPACES[name][0] ** 3, REST[name]
    found = Loaded(p, points).span()
    m = Loaded(p, points).rest(load * cube)
    edges = {"empty": 0.0, "over": 1.1 * high, **({"under": 0.5 * low} if low else {})}
    grow = {key: Loaded(p, points).rest(j * cube) for key, j in edges.items()}
    return {"range": [float(x) for x in found], "rim": list(m.rim() or (math.nan, math.nan)), "left": float(m.left),
            "errors": [float(x) for x in p["solution"].errors()], "slow": [pair(z) for z in m.slow],
            "exchange_time": float(m.packet.time), "slow_period": 2 * math.pi / m.slow[0].real / m.packet.time,
            "tones": m.packet.tone[:2].tolist(), "circle": float(p["circle"]), "mass_vector": float(p["mass_vector"]),
            "fluxes": [float(x) for x in m.fluxes], "mismatch": [m.matched(a) / cube - load for a in (0, math.pi / 2)],
            "growth": {key: float(np.abs(g.slow.imag).max() * g.packet.time) for key, g in grow.items()}}


def run(name: str, which: str) -> list:
    """Follow the packets of one test on both grids"""
    low, high, load, rim = REST[name]
    cube, runs = SPACES[name][0] ** 3, []
    fluxes_for = {"over": 1.1 * high, "under": 0.5 * low, "unchanged": 0.0}.get(which, load)
    for n, dt in GRIDS:
        m, periods = Loaded(space(name), n).rest(fluxes_for * cube), LONG
        if which == "offset":
            starts = [m.launch((load + part * rim) * cube, 0.0, sign) for part, sign in OFFSETS]
            periods = round(1.5 * 2 * math.pi / m.slow[0].real / m.packet.time, 1)
        elif which == "unchanged":                                    # the control: at rest without the packet
            m.load = load * cube                                      # only the unit of the detector's action
            starts = [m.launch(load * cube, 0.0, sign) for sign in (1, -1)]
        else:
            starts = [m.solve(m.matched(a), a) for a in ((0, math.pi / 2) if which == "matched" else (0,))]
        runs.append(follow(m, starts, periods, dt, LOST))
    return [summary(runs, i) for i in range(len(starts))]


def summary(runs: list, i: int) -> dict:
    """One packet on both grids: when and how it ended, its largest changes, and what the detector did"""
    rows = [r["rows"][:, i][np.isfinite(r["rows"][:, i, 0])] for r in runs]
    fine, count, t = rows[-1], min(map(len, rows)), runs[-1]["t"]
    most = [np.abs(x).max(axis=0) for x in rows]
    apart = np.abs(rows[0][:count] - fine[:count]).max(axis=0)
    detector = fine[:, COLUMNS.index("detector")]
    spans = np.lib.stride_tricks.sliding_window_view(detector, min(45, len(detector)))          # 2.2 exchange times
    rises = t[1:len(detector)][(detector[:-1] < 0.5) & (detector[1:] >= 0.5)]
    return {"end": [float(r["end"][i]) for r in runs], "why": [r["why"][i] for r in runs],
            **{key: [float(x[COLUMNS.index(key)]) for x in most] for key in ("circle", "neck", "constraint", "axis")},
            "apart": {key: float(apart[COLUMNS.index(key)]) for key in ("circle", "detector")},
            "full": float(spans.max(axis=1).min()), "empty": float(spans.min(axis=1).max()), "exchanges": len(rises),
            "clock": float((rises[-1] - rises[0]) / (len(rises) - 1) / 2) if len(rises) > 1 else None,
            "series": {key: np.round(fine[::5, COLUMNS.index(key)], 6).tolist()
                       for key in ("circle", "neck", "detector")}}


def shapes(name: str, k: int, m: int, mirror: int) -> dict:
    """What grows in the empty space, and for few waves also what swings slowly"""
    out = closed_shapes.growing(shape(name), k, m, mirror, least=0.001, reach=REACH, **WAYS["first"])
    found = {"grow": [[two_J, *pair(q)] for two_J, q in out["shapes"]], "unmatched": out["unmatched"]}
    if k < SOFT[0] and m < SOFT[1] and by_rule(k, m, mirror):
        found["soft"] = [pair(z) for z in closed_shapes.true_changes(shape(name), k, m, mirror, reach=SOFT[2])]
    return found


def by_rule(k: int, m: int, mirror: int) -> bool:
    """Does BAM's antipodal map allow this change, without or with half a turn of the circle?"""
    return any(allowed(k, m, mirror, turn) for turn in (False, True))


def sign(name: str, metric: bool) -> dict:
    """The sign test of docs/incoming_neck.md. Either the metric or the magnetic field pays for the packet"""
    start = launch.Launch(metric=metric, where=(space(name), Coordinate(space(name))))
    traces = [incoming.simulate(start, n, steps, 0, False, False) for n, steps in incoming.GRIDS]
    checks, found = [incoming.diagnostics(z) for z in traces], incoming.comparison(traces)
    return {"opposite": found["displacement_run"], "range": found["range_log"], "left": float(start.min_fraction),
            "quiet": all(c["quiet"] for c in checks), "resolved": all(c["resolved"] for c in checks)}


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    """All that the protocol asks for. The long runs come first"""
    work = {("run", name, "matched"): ("run", (name, "matched")) for name in SPACES}
    work.update({("run", name, which): ("run", (name, which)) for name in SPACES
                 for which in ("offset", "over", "under" if REST[name][0] else "unchanged")})
    work.update({("rest", name): ("rest", (name,)) for name in SPACES})
    work.update({("sign", name, payer): ("sign", (name, payer == "metric")) for name in WEAK
                 for payer in ("metric", "magnetic field")})
    work.update({("shapes", name, str(k), str(m), str(mirror)): ("shapes", (name, k, m, mirror))
                 for name in NEW for k in DEGREES for m in TURNS for mirror in MIRRORS})
    return work


def complete(x: dict, periods: float, rounding: float = 0.0) -> bool:
    """Does the record of one packet have both grids, a known end on each of them, and only finite numbers? A run that
    held has to end at ``periods`` with a circle that never reached the limit, and no run can end later. ``rounding``
    is for runs whose length was rounded. Numbers that belong to a gate may be anything, because then the gate fails"""
    if any(len(x.get(key, ())) != len(GRIDS) for key in ("end", "why", "circle", "constraint")):
        return False
    if not {"full", "empty", "apart"} <= set(x) or set(x["apart"]) != {"circle", "detector"}:
        return False
    room = rounding + 1e-9
    return (all(math.isfinite(a) for a in (*x["end"], *x["circle"], x["full"], x["empty"]))
            and all(abs(end - periods) <= room and circle < LOST if why == "held" else
                    why in ("gone", "not converged") and 0 <= end <= periods + room
                    for end, why, circle in zip(x["end"], x["why"], x["circle"])))


def at_rest(plan: dict) -> bool:
    """Does the calculation at rest have all numbers that the first two gates compare?"""
    return all(len(plan.get(key, ())) == 2 for key in ("errors", "range", "rim")) and "left" in plan


def incomplete(done: dict) -> list:
    """The records that lack something that the judge needs. All names have to be there"""
    counts, bad = {"matched": 2, "offset": len(OFFSETS), "unchanged": 2}, []
    for name, x in done.items():
        if name[0] == "run":
            length = (LONG,)
            if name[2] == "offset":                  # rounded to 0.1, and calculated with the points of each grid
                length = 1.5 * done["rest", name[1]].get("slow_period", math.nan), 0.051
            good = len(x) == counts.get(name[2], 1) and all(complete(y, *length) for y in x)
        elif name[0] == "rest":
            good = at_rest(x)
        elif name[0] == "shapes":
            k, m, mirror = map(int, name[2:])
            soft = k < SOFT[0] and m < SOFT[1] and by_rule(k, m, mirror)
            good = {"grow", "unmatched", *(["soft"] if soft else [])} <= set(x)
        else:
            good = {"opposite", "quiet", "resolved"} <= set(x)
        if not good:
            bad.append(" ".join(name))
    return sorted(bad)


def judge(done: dict) -> dict:
    """The gates, the predictions and the verdict, from the numbers in the archive. A partial run gets no verdict."""
    differs = sorted(" ".join(name) for name in set(jobs()) ^ set(done)) or incomplete(done)
    if differs:
        return {"tests": [], "failed_predictions": [], "verdict_class": "PARTIAL_RUN_WITHOUT_A_VERDICT",
                "not_as_registered": differs}
    plans = {name: done["rest", name] for name in SPACES}
    held = {name: done["run", name, "matched"] for name in SPACES}
    offsets = {name: done["run", name, "offset"] for name in SPACES}
    edges = {f"{name} {which}": done["run", name, which][0] for name in SPACES for which in ("over", "under")
             if ("run", name, which) in done}
    controls = {f"{name} unchanged {i}": x for name in SPACES if ("run", name, "unchanged") in done
                for i, x in enumerate(done["run", name, "unchanged"])}
    runs = {**{f"{name} matched {i}": x for name in SPACES for i, x in enumerate(held[name])}, **edges, **controls,
            **{f"{name} {part:+} {way:+}": x for name in SPACES for (part, way), x in zip(OFFSETS, offsets[name])}}
    scans = {(x[1], int(x[2]), int(x[3]), int(x[4])): y for x, y in done.items() if x[0] == "shapes"}
    signs = {payer: {name: done["sign", name, payer] for name in WEAK} for payer in ("metric", "magnetic field")}

    def stays(x):
        return x["why"] == ["held"] * len(GRIDS)

    def lost(x):
        return "held" not in x["why"]

    def near(a, b, limit):                                   # false for anything that is not a number
        return abs(a - b) <= limit

    def one_story(x):
        if stays(x):
            return near(x["apart"]["circle"], 0, LIMITS["G3_circle"]) and near(x["apart"]["detector"], 0,
                                                                               LIMITS["G3_detector"])
        return lost(x) and near(*x["end"], LIMITS["G3_end"] * max(x["end"]))

    misses = {name: [abs(a - b) for a, b in zip(plans[name]["range"], REST[name])]
              + [abs(plans[name]["rim"][1] / REST[name][3] - 1)] for name in SPACES}
    grows = {name: {" ".join(map(str, place[1:])): x["grow"] for place, x in scans.items()
                    if place[0] == name and x["grow"] and by_rule(*place[1:])} for name in NEW}
    soft = {name: {" ".join(map(str, place[1:])): [z for z in x["soft"] if abs(complex(*z)) > 1e-6]
                   for place, x in scans.items() if place[0] == name and "soft" in x} for name in NEW}
    checks = [
        {"name": "G1_the_spaces_are_at_rest", "value": {name: [*p["errors"], p["left"]] for name, p in plans.items()},
         "pass": all(near(x, 0, LIMITS["G1"]) for p in plans.values() for x in (*p["errors"], p["left"]))},
        {"name": "G2_the_numbers_at_rest_are_those_of_the_protocol", "value": misses,
         "pass": all(near(x, 0, LIMITS[key]) for miss in misses.values()
                     for x, key in zip(miss, ("G2_range", "G2_range", "G2_rim")))},
        {"name": "G3_two_grids_tell_the_same_story", "value": [key for key, x in runs.items() if not one_story(x)],
         "pass": all(map(one_story, runs.values()))},
        {"name": "G4_the_constraint_stays_small", "value": max(max(x["constraint"]) for x in runs.values()),
         "pass": all(near(c, 0, LIMITS["G4"]) for x in runs.values() for c in x["constraint"])},
        {"name": "G5_every_false_mode_is_found", "value": sum(x["unmatched"] for x in scans.values()),
         "pass": all(x["unmatched"] == 0 for x in scans.values())},
        {"name": "G6_the_sign_test_is_quiet_and_resolved",
         "value": [f"{payer} {name}" for payer, x in signs.items() for name, y in x.items()
                   if not (y["quiet"] and y["resolved"])],
         "pass": all(y["quiet"] and y["resolved"] for x in signs.values() for y in x.values())},
        {"name": "P1_the_matched_packet_stays_and_keeps_going_back_and_forth",
         "value": {name: [[max(y["circle"]), y["full"], y["empty"], y["exchanges"]] for y in x]
                   for name, x in held.items()},
         "pass": all(stays(y) and max(y["circle"]) <= LIMITS["P1_circle"] and y["full"] >= LIMITS["P1_full"]
                     and y["empty"] <= LIMITS["P1_empty"] for x in held.values() for y in x)},
        {"name": "P2_a_packet_is_lost_outside_the_range_and_at_once_if_the_fluxes_stay",
         "value": {key: x["end"] for key, x in {**edges, **controls}.items()},
         "pass": all(map(lost, edges.values())) and all(lost(x) and max(x["end"]) <= 1 for x in controls.values())},
        {"name": "P3_the_other_state_at_rest_limits_the_surplus",
         "value": {name: [y["end"] for y in x] for name, x in offsets.items()},
         "pass": all((lost if part > 1 else stays)(y) for x in offsets.values() for (part, _), y in zip(OFFSETS, x))},
        {"name": "P4_nothing_else_that_bams_rule_allows_grows_or_is_soft",
         "value": {"grows": grows, "soft": {name: {k: v for k, v in x.items() if v} for name, x in soft.items()}},
         "pass": all((set(x), len(x.get("0 0 1", []))) == (({"0 0 1"}, 1) if name in OPEN else (set(), 0))
                     for name, x in grows.items())
                 and all(len(v) == (2 if key == "0 0 1" else 0) for x in soft.values() for key, v in x.items())},
        {"name": "P5_the_sign_of_the_packet_shows_at_the_neck_if_the_metric_pays",
         "value": {payer: {name: y["opposite"] for name, y in x.items()} for payer, x in signs.items()},
         "pass": all(x["opposite"] >= LIMITS["P5"] for x in signs["metric"].values())
                 and all(x["opposite"] < LIMITS["P5"] for x in signs["magnetic field"].values())},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks if c["name"][0] == "P" and not c["pass"]]
    gates = all(c["pass"] for c in checks if c["name"][0] == "G")
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else "REGISTERED_PREDICTION_FAILED" if failed else
               "A_SPACE_WITH_FLUXES_SET_FOR_ITS_PACKET_HOLDS_IT_FOR_100_EXCHANGE_TIMES")
    return {"tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values())))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/loaded_space_prereg.md",
            **judge(done), "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_loaded_space_probe")
    folder.mkdir(parents=True)
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))      # short lists
    (folder / "probe.json").write_text(text + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("A_SPACE") else 1


if __name__ == "__main__":
    raise SystemExit(main())
