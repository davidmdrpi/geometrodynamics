#!/usr/bin/env python
"""Where the light beams stop working. Exploratory: none of this was registered.

Results: docs/light_beams.md. Five questions about the sliding neck and the beams:

- ``supports``: for which powers n of the support does the packet lose its action, with the detector tuned?
- ``means``: does it matter how the difference of the beams is averaged over the neck?
- ``growth``: how fast does a tiny difference between charged beams grow without a packet?
- ``small_neck``: do the beams last at a = 0.16?
- ``carriers``: by how many powers of e do ripples grow during one transfer if the charges have mass?

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.light_beams_limits_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger.sliding_neck_probe import FLUX, HERE, RATIO, transfer
from geometrodynamics.waves import light_beams as lb

POWERS = (4.5, 5, 6, 7, 8, 9, 10, 11, 13, 20, 50)
MASSES = (0.05, 0.1, 0.2, 0.3, math.sqrt(8 / 3))      # per charge; the last is the least that Kaluza-Klein allows


def support(a: float, power: float, *, layer: bool = True, **options) -> dict:
    """The transfer of the second test with another support, or with another mean over the neck."""
    p = lb.plan(a, ratio=RATIO, layer=layer)
    w = lb.tune(p, power, **options)
    run = transfer(a, power, w, layer=layer, **options)
    return dict(power=power, stiffness=lb.stiffness(power), raised=w - p["frequency"], trips=run["trips"],
                complete=run["complete"], broken_after=run["broken_after"], overflow=run["overflow"],
                lost=run["lost"][-1], most_lost=max(run["lost"]), detector=float(run["share"][-1]),
                difference=run["difference"], change=run["change"])


def growth(a: float, power: float, ratio: float = RATIO, trips: int = 300) -> dict:
    """Growth per round trip of a difference of 1e-8 between charged beams, without a packet."""
    p = lb.plan(a, ratio=ratio)
    p["frequency"] = lb.tune(p, power)
    system = lb.SlidingNeck(p, power=power)
    system.P[system.way > 0] *= 1 + 1e-8
    seen = []
    for _ in range(trips):
        system.round_trip()
        seen.append(system.imbalance())
    late = np.arange(trips // 2, trips)
    rate = float(np.polyfit(late, np.log(np.array(seen)[late]), 1)[0])
    return dict(a=a, power=power, energy_per_charge=ratio, rate=rate, contacts=p["contacts"],
                factor=math.exp(rate * p["contacts"]))


def carriers(a: float) -> list:
    """Growth of the shortest ripples during one transfer, from the limit of ``ripple_growth``.

    A heavier charge needs more energy per charge.
    """
    rows = []
    for mass in MASSES:
        for ratio in (5.0, 20.0, 40.0, 80.0):
            try:
                p = lb.plan(a, ratio=ratio, mass=mass)
            except ValueError:
                continue
            rows.append(dict(mass=mass, energy_per_charge=ratio, contacts=p["contacts"], weight=p["weight"],
                             powers_of_e=lb.ripple_growth(p, math.inf) * p["contacts"]))
    return rows


def call(job):
    function, arguments, options = job
    return function(*arguments, **options)


def explore(jobs: dict) -> dict:
    """All jobs in parallel. The first part of a job's key is its question, the rest its label."""
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(jobs, pool.map(call, jobs.values())))
    out = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "status": "exploratory, not registered"}
    for key, value in done.items():
        out.setdefault(key[0], {})[" ".join(str(x) for x in key[1:])] = value
    return out


def save(result: dict, name: str) -> int:
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_{name}_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for question, rows in result.items():
        for label, row in rows.items() if isinstance(rows, dict) else ():
            print(question, label, row)
    print(result["status"])
    return 0


def run_probe() -> dict:
    jobs = {("small_neck", FLUX): (support, (0.16, FLUX), {})}
    jobs.update({("growth", *k): (growth, k, {}) for k in ((0.18, FLUX, 2 * RATIO), (0.18, FLUX), (0.24, FLUX))})
    jobs.update({("supports", n): (support, (0.25, n), {}) for n in POWERS})
    jobs.update({("means", spread): (support, (0.25, FLUX), {"spread": spread}) for spread in (3.0, 100.0)})
    jobs.update({("carriers", a): (carriers, (a,), {}) for a in (0.24, 0.18)})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "light_beams_limits"))
