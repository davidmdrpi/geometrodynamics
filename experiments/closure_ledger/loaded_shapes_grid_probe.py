"""Do the growing changes at rest belong to the space or to the grid? (exploratory)

Written after the registered run of ``loaded_shapes_probe``. Its prediction P1 failed: on the space K1 at rest one
change with two waves around the circle grew with the rate 42. Here all 15 spaces at rest are calculated on three grids. A
growth of the space has the same rate on each of them. A growth of the grid has not.

Run as ``python -m experiments.closure_ledger.loaded_shapes_grid_probe FOLDER``. It takes about half an hour on four
cores. The folder keeps finished spaces."""

from __future__ import annotations

import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from experiments.closure_ledger import loaded_shapes_probe as probe
from geometrodynamics.bulk.loaded_shapes import Net, Shapes, _modes, numbers
from geometrodynamics.waves import loaded_space

KINDS = probe.KINDS + probe.FASTER
GRIDS = ({}, {"points": 60}, {"count": 22})                                 # the first is that of the registered test


def spectrum(name: str, kind, way) -> dict:
    """Slow vibrations below the reach, and everything that grows, each with both signs of the frequency"""
    m = probe.model(name, way["points"])
    net = Net(Shapes(*kind, (loaded_space.MU, m.m2, 1 / m.F), way["gauge"]), m, way["count"])
    g = numbers(m, m.still, np.zeros_like(m.still), way["damping"])
    reach, limit = way["reach"], probe.LIMITS["growing"]
    omega, _, _ = _modes(net.matrices(g), lambda w: (w.imag > limit) | (w.imag > -limit) & (np.abs(w.real) < reach))
    if net.shapes.turns:
        omega = np.delete(omega, np.argsort(np.abs(omega))[:2])
    grows = omega.imag > limit
    slow = np.sort(omega[~grows & (omega.real > 0)].real)
    growing = sorted(omega[grows], key=lambda w: abs(w.real))
    return {"slow": slow.tolist(), "growing": [[float(f"{x:.5g}") for x in (w.real, w.imag)] for w in growing]}


def call(job) -> list:
    folder, name = job
    file = folder and folder / (name.replace(" ", "-") + ".json")
    if file and file.exists():
        return json.loads(file.read_text())
    with probe.second.wave(probe.mass(name)):
        ways = [probe.way_of(name, {**probe.WAY, **grid}) for grid in GRIDS]
        done = [{probe.label(kind): spectrum(name, kind, way) for kind in KINDS} for way in ways]
    if file:
        file.write_text(json.dumps(done))
    return done


def shared(grids) -> list:
    """Growing changes of the first grid that all others have too, with a distance below half the rate"""
    first, *others = [[complex(*w) for w in grid["growing"]] for grid in grids]
    return [[w.real, w.imag] for w in first
            if all(any(abs(w - v) < w.imag / 2 for v in other) for other in others)]


def main() -> int:
    kept = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if kept:
        kept.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(probe.SPACES, pool.map(call, [(kept, name) for name in probe.SPACES])))
    now = datetime.now(timezone.utc)
    folder = probe.first.HERE / "runs" / (now.strftime("%Y%m%dT%H%M%SZ") + "_loaded_shapes_grid_probe")
    folder.mkdir(parents=True)
    result = {"timestamp_utc": now.isoformat(), "verdict_class": "EXPLORATORY_RUNS_WITHOUT_A_VERDICT", "done": done}
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))
    (folder / "probe.json").write_text(text + "\n")
    for name, grids in done.items():
        for kind in map(probe.label, KINDS):
            here = [grid[kind] for grid in grids]
            if shared(here):
                print(name, kind, "on all grids", shared(here))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
