#!/usr/bin/env python
"""Where the exchange on the mirror neck stops working. Exploratory: none of this was registered.

Results: docs/neck_support.md. Necks, packet and M* are those of neck_support_probe.py.

- ``uneven``: how even must the beams start? Every shell's energy is changed at random by 1, 3 or 10%.
- ``growth``: by how much does a tiny difference between two runs grow during M* round trips?
- ``twice_as_long``: does the packet get its action back?
- ``resolution``: the share at M* for thinner shells.
- ``sizes``: larger packets.
- ``held_radius``: the packet of P5 again. Its electric field has weight, but the radius is held.
- ``raised``: the packet of P5 again, for a detector whose frequency is raised by this part.
- ``phases``: a packet with a phase between the two of the registered test.
- ``flux``: other necks, down to one that opens.
- ``pushes``: how large a push of the radius does a neck without charges survive?
- ``slow_shapes``: P7 again for the empty neck, down to a growth of half an e-fold during M* round trips.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_support_limits_probe
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from experiments.closure_ledger.light_beams_limits_probe import explore, save
from experiments.closure_ledger.neck_support_probe import LARGE, NECKS, RATIO, SHAPES, SMALL, design, transfer
from geometrodynamics.bulk import neck_support as ns
from geometrodynamics.waves import mirror_neck as mn

FLUXES = (0.36, 0.37, 0.38, 0.40, 0.45, 0.48)         # with u = b^2
SHELLS = {"128": dict(shells=128, width=0.08), "256": dict(shells=256, width=0.04, dt=0.02)}
RAISED = (0.0014, 0.0018, 0.0022, 0.0026, 0.003, 0.0034)
SLOWEST = 1e-4                                        # per b

given = lru_cache(None)(design)                       # once in every process


def run(flux: float, light: float, size: float = SMALL, trips: int = 1, raised: float = 0.0, **options) -> dict:
    """The registered transfer for ``trips`` times M* round trips. The detector's frequency is raised by a part."""
    g = given(flux, light)
    x = transfer(flux, light, {**g, "trips": trips * g["trips"], "frequency": g["frequency"] * (1 + raised)}, size,
                 **options)
    return {"share_at_M": x["share_by_trip"][g["trips"] - 1] if len(x["share_by_trip"]) >= g["trips"] else None,
            **{k: v for k, v in x.items() if k != "share_by_trip"}}


def start(flux: float, light: float, size: float, part: float, seed: int):
    g = given(flux, light)
    p = dict(mn.plan(flux, light, RATIO, b=g["b"], tuned=False), frequency=g["frequency"])
    s = mn.MirrorNeck(p, size * p["b"] ** 3)
    s.energy = s.energy * (1 + part * np.random.default_rng(seed).normal(size=len(s.energy)))
    s.push = float(s.energy @ s.moving_layer(s.near(s.X), s.y)[0])            # the brane is at rest
    return s, g["trips"]


def uneven(flux: float, light: float, part: float, seed: int) -> dict:
    s, trips = start(flux, light, SMALL, part, seed)
    radius = max(s.round_trip() for _ in range(trips))
    return dict(share=float(s.detector_action() / s.action), waves=float(s.wave_action() / s.action), radius=radius,
                uneven=s.unevenness())


def growth(flux: float, light: float) -> list:
    """Difference of places and energies between two runs without a packet, over the first one of 10^-7."""
    (a, trips), (b, _) = start(flux, light, 0, 0, 1), start(flux, light, 0, 1e-7, 1)
    seen = []
    for _ in range(trips):
        a.round_trip(), b.round_trip()
        seen.append(float(np.sqrt(np.mean((b.energy / a.energy - 1) ** 2) + np.mean((b.X - a.X) ** 2)) / 1e-7))
    return seen


def push(flux: float, light: float, way: int, trips: int = 8) -> dict:
    """Two pushes of the radius over b, outward (way = 1) or inward (-1). After the larger one the neck is lost.

    ``lost`` says by how much the radius had changed then, and after how many round trips.
    """
    p = mn.plan(flux, light, RATIO, b=given(flux, light)["b"], tuned=False)
    holds, fails, lost = 0.005, mn.LOST, None
    for _ in range(6):
        size = math.sqrt(holds * fails)
        s = mn.MirrorNeck(p, modes=2, charged=False, kick=way * size)
        try:
            for _ in range(trips):
                s.round_trip()
            holds = size
        except mn.RadiusLost as crossing:
            fails, lost = size, {"change_over_b": crossing.change, "round_trips": crossing.time / p["period"]}
    return dict(holds=holds, fails=fails, lost=lost)


def slow_shapes(flux: float, kind: str, index: int) -> dict:
    """The count of P7 from the growth SLOWEST, for two places of the outer boundary."""
    return {str(far): ns.growing_modes(flux, index, kind, margin=SLOWEST, far=far) for far in (14.0, 28.0)}


def run_probe() -> dict:
    jobs = {}
    for neck in NECKS:
        jobs[("growth", *neck)] = growth, neck, {}
        jobs[("twice_as_long", *neck)] = run, neck, {"trips": 2}
        jobs.update({("resolution", *neck, name): (run, neck, change) for name, change in SHELLS.items()})
        jobs.update({("sizes", *neck, size): (run, (*neck, size), {}) for size in (0.03, 0.1)})
        jobs[("held_radius", *neck)] = run, (*neck, LARGE), {"rigid": True}
        jobs.update({("raised", *neck, part): (run, (*neck, LARGE), {"raised": part}) for part in RAISED})
        jobs[("phases", *neck, 0.25)] = run, neck, {"phase": math.pi / 4}
        jobs.update({("pushes", *neck, way): (push, (*neck, way), {}) for way in (1, -1)})
        jobs.update({("uneven", *neck, part, seed): (uneven, (*neck, part, seed), {})
                     for part in (0.01, 0.03, 0.1) for seed in (1, 2)})
    jobs.update({("flux", flux): (run, (flux, 1.0), {}) for flux in FLUXES})
    jobs.update({("slow_shapes", flux, kind, k): (slow_shapes, (flux, kind, k), {})
                 for flux, _ in NECKS for kind, indices in SHAPES.items() for k in indices})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "neck_support_limits"))
