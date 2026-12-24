#!/usr/bin/env python
"""Checks of the second light-beam test, made after its review. Exploratory: none of this was registered.

Results: docs/light_beams.md. Three questions:

- ``precision``: how much do the packet's loss and the detector's reading depend on the time step and the shells?
- ``parts``: who holds the packet's action at the end?
- ``no_layer``: does the transfer need the support's layer at the mouth? ``designs`` has the static numbers.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.light_beams_checks_probe
"""

from __future__ import annotations

import math

import numpy as np

from experiments.closure_ledger.light_beams_limits_probe import explore, save, support
from experiments.closure_ledger.sliding_neck_probe import ANGLES, FIRM, FLUX, RATIO, transfer
from geometrodynamics.waves import light_beams as lb

HALF_STEP = {"dt": 0.01}
THIN_SHELLS = {"shells": 192, "thickness": 0.08}


def precision(a: float, power: float, retuned: bool, **options) -> dict:
    """The transfer of the second test with ``options``, with the detector ``retuned`` for them or not.

    The detector's reading swings, so its range over the last twelve round trips is given as well.
    """
    w = lb.tune(lb.plan(a, ratio=RATIO), power, **(options if retuned else {}))
    run = transfer(a, power, w, **options)
    lost, detector = np.array(run["lost"]), np.array(run["share"])
    return dict(frequency=w, complete=run["complete"], lost=float(lost[-1]), detector=float(detector[-1]),
                last_twelve={"lost": [float(lost[-12:].min()), float(lost[-12:].max())],
                             "detector": [float(detector[-12:].min()), float(detector[-12:].max())]},
                difference=run["difference"], energy_left=run["change"]["total"])


def designs() -> list:
    """What the first test fixes beforehand, for the support with and without a layer at the mouth."""
    rows = []
    for a in (0.18, 0.19, 0.21, 0.22, 0.24, 0.26):
        for layer in (True, False):
            p = lb.plan(a, ratio=RATIO, layer=layer)
            share = lb.calculated_shares(p, round(p["contacts"]))["share"][-1]
            rows.append(dict(a=a, layer=p["layer"], share=float(share), **{
                name: float(p[name]) for name in ("energy", "weight", "strain", "contacts", "frequency")}))
    return rows


def parts(a: float, power: float) -> dict:
    """Action of the waves, the detector and the beams with the neck at M*, over the packet's.

    It is the symplectic product of two runs, with packets a quarter period apart, less a run without a packet
    (``SlidingNeck.pairs``). For a weak packet the parts add up to 1.
    """
    p = lb.plan(a, ratio=RATIO)
    p["frequency"] = lb.tune(p, power)
    action, out = p["b"] ** 2 * p["angle"] / 8, {}

    def end(size, phase=0.0):
        system = lb.SlidingNeck(p, size, phase, power=power)
        for _ in range(round(p["contacts"])):
            system.round_trip()
        return system.pairs()
    still = end(0.0)
    for name, size in (("weak", 1e-6 * action), ("usual", action)):
        one, two = end(size), end(size, math.pi / 2)
        out[name] = {}
        for part, (q, k) in still.items():
            (x, y), (z, w) = one[part], two[part]
            out[name][part] = float((x - q) @ (w - k) - (y - k) @ (z - q)) / 2 / size
    return out


def run_probe() -> dict:
    fine = min(ANGLES)
    jobs = {("precision", fine, FIRM, "half_step_retuned"): (precision, (fine, FIRM, True), HALF_STEP)}
    for a in ANGLES:
        for n in (FLUX, FIRM):
            jobs["precision", a, n, "thin_shells_retuned"] = (precision, (a, n, True), THIN_SHELLS)
            if (a, n) != (fine, FLUX):                              # gate G4 of the second test has this one
                jobs["precision", a, n, "half_step"] = (precision, (a, n, False), HALF_STEP)
    jobs.update({("parts", n): (parts, (0.26, n), {}) for n in (FLUX, FIRM)})
    jobs.update({("no_layer", n): (support, (0.25, n), {"layer": False}) for n in (FLUX, FIRM)})
    jobs["designs", "all"] = (designs, (), {})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "light_beams_checks"))
