"""Exploratory: more shapes of the closed space with a vortex on each neck, and how light its field may be.

This is not registered and gives no verdict. Results: docs/vortex_shapes.md. Registered test: vortex_shapes_probe.py.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_shapes_limits_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger import vortex_opening_probe as opening
from experiments.closure_ledger import vortex_shapes_probe as probe
from experiments.closure_ledger.second_flux_probe import MIRRORS, allowed, pair
from geometrodynamics.bulk import closed_shapes, two_flux_space
from geometrodynamics.bulk.neck_opening import rk4

# k, m, and what is changed against the registered scan. False changes of the two potentials only oscillate. But they
# come in equal pairs, and rounding then lets the fast ones seem to grow with rates up to 0.005. So 0.01 counts there.
MORE = {
    "finer bumps": (range(9, 14), range(3), {}), "shorter waves": (range(4), range(5, 9), {"least": 0.01}),
    "faster oscillations": (range(3), range(2), {"reach": 40.0, "points": 60, "least": 0.01})}
LIGHT = {                       # masses M b near the one for which a wave around the circle begins to grow
    0.66: (1.65, 1.75, 1.95, 2.05), 0.70: (1.55, 1.65, 1.80, 1.90), 0.74: (1.40, 1.50, 1.65, 1.75),
    0.78: (1.30, 1.40, 1.55, 1.65)}
NARROW = 0.05                                           # their b
PLACES = (1.5, 2.5, 5.0, 10.0)                          # distances from the neck over b, in the space at rest


def more(kind: str, name: str, k: int, m: int, mirror: int) -> dict:
    """One case of the scan on one of the registered spaces, in the second way"""
    change = {**probe.WAYS["second"], "reach": probe.REACH, "least": probe.SLOWEST[name], **MORE[kind][2]}
    out = closed_shapes.growing(probe.space(name), k, m, mirror, **change)
    return {"grow": [[two_J, *pair(q)] for two_J, q in out["shapes"]], "false": out["false"],
            "unmatched": out["unmatched"]}


def light(flux: float, mass: float) -> dict:
    """The softest wave around the circle in a space with a light field, with the share in the middle of the window"""
    share = sum(two_flux_space.vortex_window(flux, mass)) / 2
    x = two_flux_space.with_vortex(two_flux_space.two_numbers(flux, share), mass)["x"]
    p = probe.solve(NARROW, flux, mass, share)
    W, s = p["circle"], p["solution"]
    wave = closed_shapes.true_changes(p, 0, 1, 1, reach=1.5 / W)
    return {"share": share, "circle": W, "mass_times_circle": s.mass * W, "wave": pair(wave[0] * W * W),
            "expected": {"mass_times_circle": x ** -0.5, "wave": two_flux_space.wave_around(x)}, "errors": s.errors()}


def soft(W, g, mass: float, vev: float):
    """Largest rate of a wave with 1 to 3 periods around a long tube of radius W at rest, with any strength g"""
    along, across = mass ** 2 * (3 * g * g / vev ** 2 - 1) / 2, mass ** 2 * (g * g / vev ** 2 - 1) / 2
    squares = [np.sqrt((along - across) ** 2 / 4 + 4 * m * m / W ** 4) - (along + across) / 2 - (m * m + 1) / W ** 2
               for m in (1, 2, 3)]
    return np.sqrt(np.maximum(np.max(squares, axis=0), 0))


def later(nodes: int) -> dict:
    """Has the wave time to grow while the neck opens and collapses? A rough estimate for docs/vortex_opening.md.

    At every place and time the space is taken as a long tube at rest, with the circle and the field of that moment.
    ``exponent`` adds up the rate of the softest wave over the time that a clock at that place shows. This cannot be
    trusted near the tip. There the same rule lets even the vortex at rest decay, and it does not.
    """
    space, modes = opening.setup()
    trial, _, _, (y, v), t, dt, *_ = opening.incoming_solution(space, modes, nodes, True)
    m, b = trial.model, space["b"]
    start = math.exp(m.tip[2] @ y[2])
    exponent, clock, below, peak, step, before, least = 0.0, 0.0, 0.0, start, 0.0, None, math.inf
    while True:
        tip = math.exp(m.tip[2] @ y[2])
        W = m.W * np.exp(y[1])
        now = m.N * np.exp(y[0]), soft(W, m.g + m.W * y[5], space["mass"], space["vev"])
        before = before or now
        clock = clock + step * (before[0] + now[0]) / 2
        below = below + step * (before[0] * (before[1] > 0) + now[0] * (now[1] > 0)) / 2
        exponent = exponent + step * (before[0] * before[1] + now[0] * now[1]) / 2
        peak, before, least = max(peak, tip), now, min(least, W[-1] * space["mass"])
        if peak > 14 and tip < 3:                            # where the grids of that report still agree
            break
        step = min(dt, 0.0025 / max(0.1, np.abs(v[:3]).max()))
        y, v = rk4(m, y, v, step)
        t += step
    at = m.ell / b
    return {"start": start, "peak": peak, "least_mass_times_circle": float(least), "clock": float(clock[-1] / b),
            "below": float(below[-1] / b), "at_the_equator": float(exponent[-1]),
            "at_places": [float(np.interp(x, at, exponent)) for x in PLACES]}


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    work = {("light", str(flux), str(mass)): ("light", (flux, mass)) for flux in LIGHT for mass in LIGHT[flux]}
    work.update({("later", str(nodes)): ("later", (nodes,)) for nodes in (80, 96)})
    for kind, (degrees, turns, _) in MORE.items():
        for name in probe.MAIN:
            for k in degrees:
                for m in turns:
                    for mirror in MIRRORS:
                        work["more", kind, name, str(k), str(m), str(mirror)] = ("more", (kind, name, k, m, mirror))
    return work


def summary(done: dict) -> dict:
    """What is said about these runs, as a few numbers and flags"""
    scans = {name: x for name, x in done.items() if name[0] == "more"}
    grown = [name[1:] for name, x in scans.items() if x["grow"]]
    by_rule = [x for x in grown if any(allowed(*map(int, x[2:]), turn) for turn in (False, True))]
    unmatched = sum(x["unmatched"] for x in scans.values())
    waves = [x for name, x in done.items() if name[0] == "light"]
    return {"cases": len(scans), "unmatched": unmatched, "grown": [" ".join(x) for x in grown],
            "checks": {"nothing_more_grows_that_bams_rule_allows": not by_rule,
                       "every_false_mode_is_found": unmatched == 0,
                       "the_wave_grows_only_and_always_below_root_five": all(
                           (x["wave"][0] > 0) == (x["mass_times_circle"] < math.sqrt(5)) for x in waves)}}


def main() -> int:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values(), chunksize=2)))
    result = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "status": "EXPLORATORY_NO_VERDICT",
              **summary(done), "done": {" | ".join(name): value for name, value in done.items()}}
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    folder = probe.HERE / "runs" / f"{stamp}_vortex_shapes_limits_probe"
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    print(*(result[name] for name in ("cases", "unmatched", "grown", "checks")))
    for name, x in done.items():
        if name[0] == "light":
            print(*name[1:], "share %.4f  M W %.3f  wave %+.4f, expected %+.4f" % (
                x["share"], x["mass_times_circle"], x["wave"][0], x["expected"]["wave"]))
        if name[0] == "later":
            print(*name, x)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
