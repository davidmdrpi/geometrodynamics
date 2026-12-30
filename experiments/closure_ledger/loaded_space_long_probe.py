"""Exploratory: do the packets of docs/loaded_space.md stay longer than 100 exchange times? Nothing here was registered.

All 15 cases of the two registered tests that kept their packets for 100 exchange times are followed for 300, on the
coarser one of their two grids. If one of them is lost, it is followed again on the finer grid. For stretches of 20
exchange times I also fit the two slow swings of the space to the circle at the equator, to see whether they grow.

It takes about 22 minutes on four cores.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_long_probe
"""

from __future__ import annotations

import json
import math
import os
import re
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger import loaded_space_probe as first, loaded_space_vibrations_probe as second
from geometrodynamics.waves.loaded_space import Loaded, follow

PERIODS, STRETCH, PHASES = 300, 20, (0.0, math.pi / 2)                                      # in exchange times
KEPT = {"first": ("old", *"ABCDF"), "second": (*second.KEEP, *second.KEEP_IN_RESONANCE)}


def swings(t: np.ndarray, circle: np.ndarray, rates: list) -> list:
    """Sizes of the slower and of the faster slow swing in ln(circle), for each full stretch. Rates are per T"""
    out = []
    for start in np.arange(0, t[-1] - STRETCH + 1e-9, STRETCH):
        here = (t >= start) & (t < start + STRETCH)
        parts = [np.ones(here.sum())] + [f(rate * t[here]) for rate in rates for f in (np.cos, np.sin)]
        fit = np.linalg.lstsq(np.stack(parts, 1), circle[here], rcond=None)[0]
        out.append([round(math.hypot(*fit[1:3]), 5), round(math.hypot(*fit[3:5]), 5)])
    return out


def both(m: Loaded, periods: int, dt: float) -> dict:
    """Both matched packets: how they end, their largest changes, what the detector does, and the slow swings"""
    r, out = follow(m, [m.solve(m.matched(a), a) for a in PHASES], periods, dt, first.LOST), {}
    for i, x in enumerate(first.summary([r], i) for i in range(len(PHASES))):
        for key in ("why", "end", "circle", "constraint"):
            out.setdefault(key, []).append(x[key][0])
        for key in ("full", "empty", "exchanges"):
            out.setdefault(key, []).append(x[key])
        good = np.isfinite(r["rows"][:, i, 0])
        out.setdefault("swings", []).append(
            swings(r["t"][good], r["rows"][good, i, 0], [z.real * m.packet.time for z in m.slow]))
    return out


def long(test: str, name: str, periods: int = PERIODS) -> list:
    """A case on the coarser grid, and on the finer one as well if a packet is lost"""
    probe, mass = (first, 1.5) if test == "first" else (second, second.SPACES[name][4])
    out = []
    with second.wave(mass):
        for n, dt in first.GRIDS if test == "first" else second.grids(name):
            m = Loaded(probe.space(name), n).rest(probe.REST[name][2] * probe.SPACES[name][0] ** 3)
            out.append({"points": n, "step": dt, **both(m, periods, dt)})
            if out[-1]["why"] == ["held"] * len(PHASES):
                break
    return out


def call(job):
    return long(*job)


def jobs() -> list:
    """The smallest necks come first, because they take longest"""
    work = [(test, name) for test, names in KEPT.items() for name in names]
    return sorted(work, key=lambda x: (first if x[0] == "first" else second).SPACES[x[1]][0])


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work)))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "report": "docs/loaded_space.md",
            "verdict_class": "EXPLORATORY_RUNS_WITHOUT_A_VERDICT",
            "done": {" | ".join(name): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    folder = first.HERE / "runs" / (now + "_loaded_space_long_probe")
    folder.mkdir(parents=True)
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))      # short lists
    (folder / "probe.json").write_text(text + "\n")
    for name, runs in result["done"].items():
        for x in runs:
            print(name, {key: value for key, value in x.items() if key != "swings"})
    print(result["verdict_class"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
