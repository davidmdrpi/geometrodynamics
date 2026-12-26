"""Exploratory: how far does the registered result of the second flux reach, and what happens after a larger change?

This is not registered and gives no verdict. Registered test: second_flux_probe.py. Results: docs/second_flux.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_limits_probe
"""

from __future__ import annotations

import functools
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
from scipy.interpolate import CubicSpline

from experiments.closure_ledger.second_flux_probe import HERE, MIRRORS, NECKS, WAYS, pair
from geometrodynamics.bulk import closed_shapes, two_flux_space

RADII = (0.03, 0.05, 0.1, 0.2)
FLUXES = (0.2, 0.3, 0.4, 0.45, 0.5, 0.53, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9)
LAST = {"A": (0.075, 0.50), "B": (0.105, 0.64), "C": (0.16, 0.66)}          # the necks of kept_action.md
OTHERS = {"little flux": (0.085, 0.55), "much flux": (0.085, 0.90), "wide neck": (0.2, 0.70)}
FINER = {"first": {"gauge": 1.0, "points": 76}, "second": {"gauge": 3.0, "points": 88}}
MAP = {"first": {"gauge": 1.0, "points": 56}, "second": {"gauge": 3.0, "points": 66}}      # b = 0.03 needs more points
PLACES = {"allowed": (0, 1), "odd": (0, -1), "first": (1, 1)}               # degree k and sign, all with m = 0
SIZES = (1.1, 2.0, 5.0, 20.0)
MATTER = {"light around the circle": (0, -1), "dust": (0, 0), "strings in the volume": (1, 0),   # energy ~ a^s L^d
          "branes across the circle": (4, 0), "field wound around the circle": (4, -1),
          "zero-point energy of the circle": (4, -5)}


@functools.lru_cache(None)
def space(b: float, flux: float) -> dict:
    return two_flux_space.static_space(b, flux)


def slow(b: float, flux: float) -> dict:
    """The changes with m = 0 that grow: for k = 0 even, which BAM's rule allows, and for k = 0 odd and k = 1 even"""
    p, out = space(b, flux), {}
    for name, (k, mirror) in PLACES.items():
        out[name] = {}
        for way, options in MAP.items():
            found = closed_shapes.growing(p, k, 0, mirror, **options)
            out[name][way] = sorted((pair(q) for _, q in found["shapes"]), key=lambda z: (-round(z[0], 5), z[1]))
            out["unmatched"] = out.get("unmatched", 0) + found["unmatched"]
    return {"second": p["second"], "Lambda": float(p["Lambda"]), **out,
            "slow": [{name: pair(x[name]) for name in x} for x in closed_shapes.what_moves(p, points=56)]}


def shapes(b: float, flux: float, k: int, m: int, mirror: int, way: str, fast: bool) -> dict:
    """As in the registered test. If ``fast``, then with oscillations up to 2 / b on a finer grid."""
    options = dict(FINER[way], reach=2 / b) if fast else WAYS[way]
    out = closed_shapes.growing(space(b, flux), k, m, mirror, **options)
    return {"grow": [[two_J, *pair(q)] for two_J, q in out["shapes"]], "false": out["false"],
            "unmatched": out["unmatched"]}


def matter(flux: float) -> dict:
    """For small necks: where neither slow change grows, if other matter takes the place of a part of the second flux

    The limits are values of P^2 over that without other matter. The rates are those in the middle, over b^2.
    """
    parts, fine, names = np.linspace(0, 1, 21), np.linspace(0, 1, 4001)[:-1], ("Lambda", "neck", "light")
    known = [two_flux_space.two_numbers(flux, part) for part in parts]
    between = CubicSpline(parts, [[x[name] for name in names] for x in known])
    out = {}
    for name, powers in MATTER.items():
        found = [two_flux_space.with_matter(dict(zip(names, between(part))), *powers) for part in fine]
        good = [i for i, x in enumerate(found)
                if x["energy"] > 0 and np.all(x["rates"].real < 0) and np.all(np.abs(x["rates"].imag) < 1e-12)]
        out[name] = None
        if good:
            x = found[good[len(good) // 2]]
            out[name] = {"from": fine[good[0]], "to": fine[good[-1]], "gaps": len(good) < good[-1] - good[0] + 1,
                         "energy": float(x["energy"]), "Lambda": float(x["Lambda"]),
                         "rates2": [pair(z) for z in x["rates"]]}
    return out


def large(flux: float, change: float) -> dict:
    """Volume and circle after a push, with necks that follow at once"""
    out = two_flux_space.large_motion(flux, change)
    necks, last = out["necks"], out["count"] - 1
    sizes = [x for x in SIZES if x <= out["circle"][-1] * 1.000001] if change > 0 else [out["circle"][-1]]
    way = []
    for size in sizes:
        sign = math.copysign(1, change)
        folds = float(np.interp(sign * size, sign * out["circle"], out["folds"]))
        way.append({"circle": size, "folds": folds, "volume": float(np.interp(folds, out["folds"], out["volume"]))})
    return {"rate": out["rate"], "way": way, "smallest": out["smallest"], "constraint": out["constraint"],
            "first_law": out["first_law"], "last_neck": {name: float(x[last]) for name, x in necks.items()}}


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    work = {("large", str(Q), str(c)): ("large", (Q, c)) for Q in (0.85, 0.75, 0.7, 0.67, 0.6) for c in (-0.01, 0.01)}
    work.update({("fast", name, str(k), str(m), str(mirror), way): ("shapes", (*neck, k, m, mirror, way, True))
                 for name, neck in NECKS.items() for k in range(2, -1, -1) for m in range(2) for mirror in MIRRORS
                 for way in FINER})
    higher = [(k, m) for k in range(13, 8, -1) for m in range(3)] + [(k, m) for k in range(4) for m in range(5, 10)]
    work.update({("higher", str(k), str(m), str(mirror), way): ("shapes", (*NECKS["B"], k, m, mirror, way, False))
                 for k, m in higher for mirror in MIRRORS for way in WAYS})
    work.update({("other", name, str(k), str(m), str(mirror), way): ("shapes", (*neck, k, m, mirror, way, False))
                 for name, neck in OTHERS.items() for k in range(5) for m in range(3) for mirror in MIRRORS
                 for way in WAYS})
    work.update({("map", str(b), str(Q)): ("slow", (b, Q)) for b in RADII for Q in FLUXES})
    work.update({("last", name): ("slow", neck) for name, neck in LAST.items()})
    work.update({("matter", str(Q)): ("matter", (Q,)) for Q in FLUXES})
    return work


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values())))
    scans = [x for name, x in done.items() if "unmatched" in x]
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "verdict_class": "EXPLORATORY_NO_VERDICT",
            "unmatched": sum(x["unmatched"] for x in scans), "done": {" | ".join(name): x for name, x in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_second_flux_limits_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    print(result["verdict_class"], "false changes that were not found:", result["unmatched"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
