"""Do the growing changes at rest belong to the space or to the grid? (exploratory)

Written after the registered run of ``loaded_shapes_probe``. Its prediction P1 failed: on the space K1 at rest one
change with two waves around the circle grew with the rate 42. Here four spaces at rest are calculated on three grids:
K1, K2 with a similar change that the registered test did not count, and A and R3 for comparison. A growth of the space
has the same rate on each grid. A growth of the grid has not. Some fast changes do have nearly the same rate on all
three grids. So the fourth column has eight times the damping of the time steps, on the first grid. True changes do not
feel it.

Run as ``python -m experiments.closure_ledger.loaded_shapes_grid_probe FOLDER``. It takes about half an hour on four
cores. The folder keeps finished parts."""

from __future__ import annotations

import json
import math
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from experiments.closure_ledger import loaded_shapes_probe as probe
from geometrodynamics.bulk.loaded_shapes import Net, Shapes, _flow, numbers
from geometrodynamics.waves import loaded_space

SPACES = ("K1", "K2", "A", "R3")
KINDS = probe.KINDS + probe.FASTER
GRIDS = ({}, {"points": 60}, {"count": 22}, {"damping": 8 * probe.WAY["damping"]})     # the first is the registered one


def spectrum(name: str, kind, way) -> dict:
    """Slow vibrations below the reach, and everything that grows, each with both signs of the frequency"""
    m = probe.model(name, way["points"])
    net = Net(Shapes(*kind, (loaded_space.MU, m.m2, 1 / m.F), way["gauge"]), m, way["count"])
    g = numbers(m, m.still, np.zeros_like(m.still), way["damping"])
    reach, limit = way["reach"], probe.LIMITS["growing"]
    omega = 1j * np.linalg.eigvals(_flow(*net.matrices(g)))
    omega = omega[(omega.imag > limit) | (omega.imag > -limit) & (np.abs(omega.real) < reach)]
    if net.shapes.turns:
        omega = np.delete(omega, np.argsort(np.abs(omega))[:2])
    grows = omega.imag > limit
    slow = np.sort(omega[~grows & (omega.real > 0)].real)
    growing = sorted(omega[grows], key=lambda w: abs(w.real))
    return {"slow": slow.tolist(), "growing": [[float(f"{x:.5g}") for x in (w.real, w.imag)] for w in growing]}


def call(job) -> dict:
    folder, name, kind, grid = job
    file = folder and folder / f"{name}-{probe.label(kind).replace(' ', '-')}-{grid}.json"
    if file and file.exists():
        return json.loads(file.read_text())
    with probe.second.wave(probe.mass(name)):
        done = spectrum(name, kind, probe.way_of(name, {**probe.WAY, **GRIDS[grid]}))
    if file:
        file.write_text(json.dumps(done))
    return done


def shared(grids) -> list:
    """Growing changes of the first grid that the two others also have, within half the rate: the frequency, the rate
    on all three grids, and that of the nearest growing change with eight times the damping"""
    first, *others = [[complex(*w) for w in grid["growing"]] for grid in grids]
    near = [[min(other, key=lambda v: abs(v - w), default=math.inf) for other in others] for w in first]
    return [[w.real, w.imag, *(complex(v).imag for v in found)] for w, found in zip(first, near)
            if all(abs(v - w) < w.imag / 2 for v in found[:2])]


def main() -> int:
    kept = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if kept:
        kept.mkdir(parents=True, exist_ok=True)
    jobs = [(kept, name, kind, grid) for name in SPACES for grid in range(len(GRIDS)) for kind in KINDS]
    done = {name: [{} for _ in GRIDS] for name in SPACES}
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        for (_, name, kind, grid), result in zip(jobs, pool.map(call, jobs)):
            done[name][grid][probe.label(kind)] = result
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
                print(name, kind, "on all grids", [x for x in shared(here) if x[0] >= 0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
