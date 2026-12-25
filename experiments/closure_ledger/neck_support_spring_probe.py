#!/usr/bin/env python
"""The brane neck again, with a detector whose spring has weight. Exploratory: none of this was registered.

Results: docs/neck_support.md, "Found later". In the registered runs the energy of the detector's restoring force had no
weight. So the energy of the hole swung although none flowed through the mouth, and Einstein's equations forbid that.
Here it is spread like the energy of the detector's field, and has weight. Then the energy of the hole stays constant.

- ``registered``: the packets of P1, P4 and P5 again.
- ``raised``: the packets of P1 and P5 for a detector whose frequency is raised by this part.
- ``slower``: how much a full detector lowers its own frequency, and what this means for large packets (an estimate).

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_support_spring_probe
"""

from __future__ import annotations

import math

from experiments.closure_ledger.light_beams_limits_probe import explore, save
from experiments.closure_ledger.neck_support_limits_probe import given
from experiments.closure_ledger.neck_support_probe import LARGE, NECKS, RATIO, SMALL, transfer
from geometrodynamics.waves import mirror_neck as mn

RAISED = {SMALL: (4e-4, 6e-4, 8e-4), LARGE: (3.5e-3, 5.5e-3, 6.5e-3, 8.5e-3)}


def run(flux: float, light: float, size: float, raised: float = 0.0, **options) -> dict:
    g = given(flux, light)
    x = transfer(flux, light, {**g, "frequency": g["frequency"] * (1 + raised)}, size, heavy_spring=True, **options)
    return {name: value for name, value in x.items() if name != "share_by_trip"}


def slower(flux: float, light: float, heavy: bool, trips: int = 12) -> dict:
    """No packet, and a detector that holds the action J. Its frequency falls by the part ``fall`` J / b^3.

    Two coupled swings, of which one slows down like this, can exchange all of their action only up to ``largest``
    b^3, whatever their tuning. This is where the fall of the frequency is eight times the strength of the coupling.
    """
    g = given(flux, light)
    p = dict(mn.plan(flux, light, RATIO, b=g["b"], tuned=False), frequency=g["frequency"])
    lost, sizes = [], (1e-4, 0.03)
    for size in sizes:
        s = mn.MirrorNeck(p, modes=2, heavy_spring=heavy)
        s.flux, turned, angle = math.sqrt(2 * s.w * size * p["b"] ** 3 / p["loop"]), 0.0, 0.0
        for _ in range(trips * s.steps):
            s.step()
            now = math.atan2(s.w * s.theta, p["loop"] * s.flux)
            turned, angle = turned + (now - angle + math.pi) % (2 * math.pi) - math.pi, now
        lost.append(1 - turned / (s.w * s.time))
    fall = (lost[1] - lost[0]) / (sizes[1] - sizes[0])
    coupling = math.pi / (2 * g["trips"] * p["period"])                       # a small packet needs M* round trips
    return {"fall": fall, "largest": 8 * coupling / (p["frequency"] * fall)}


def run_probe() -> dict:
    jobs = {}
    for n in NECKS:
        jobs[("registered", *n, "P1", "0")] = (run, (*n, SMALL), {})
        jobs[("registered", *n, "P1", "90")] = (run, (*n, SMALL), {"phase": math.pi / 2})
        jobs[("registered", *n, "P4")] = (run, (*n, SMALL), {"late": 0.5})
        jobs[("registered", *n, "P5")] = (run, (*n, LARGE), {})
        jobs.update({("raised", *n, size, part): (run, (*n, size, part), {})
                     for size, parts in RAISED.items() for part in parts})
        jobs.update({("slower", *n, name): (slower, (*n, heavy), {})
                     for name, heavy in (("registered", False), ("with weight", True))})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "neck_support_spring"))
