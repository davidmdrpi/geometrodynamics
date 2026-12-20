"""A passive spring and internal mass for the real #406 converter."""

import json
from dataclasses import replace

import numpy as np

from . import launch_phase as launch
from .reciprocal_storage import Resonator, evolve, orbit

OUT = launch.OUT.parent / "20261218_passive_converter"
CARRIER = 1024 * (1 - 0.802)
PRIMARY_RATIO = np.sqrt(2)


def spring(design, ratio=PRIMARY_RATIO):
    """Match the negative eigenresponse at CARRIER, retaining the positive one."""
    eig, U = np.linalg.eigh(design.reflector())
    if not (eig[0] < 0 < eig[1] and np.isfinite(ratio) and ratio > 1):
        raise ValueError("need one negative line and a pole above the carrier")
    omega = ratio * CARRIER
    k = -eig[0] * (ratio**2 - 1)
    return Resonator(omega, (U * [k, eig[1]]) @ U.T, np.sqrt(k * omega / 2) * U[:, 0])


def static(design):
    g = abs(design.convert)
    return replace(design, hard_shift=g, soft_shift=g)


def contraction(
    row, steps, control=False, *, ratio=PRIMARY_RATIO, trace=None, phase=None
):
    d, rim = launch.setup()
    phi = launch.transport(row)["source_phase"] if phase is None else phase
    run = evolve(
        row,
        static(d) if control else d,
        steps,
        rim=rim,
        real_converter=True,
        real_source=True,
        resonator=None if control else spring(d, ratio),
        source_phase=phi,
        trace=trace,
    )
    v = run["reunion"]
    share = v["stored"] / v["action"]
    return {
        "phase": phi,
        "steps": steps,
        "share": share,
        "minimum": run["share_min"],
        "reunion": v,
        "after": run["after"],
        "errors": run["errors"],
        "pass": bool(
            min(share, run["share_min"]) >= 0.90
            and max(abs(v[key] - 1) for key in ("A_ratio", "catch_ratio")) <= 0.05
        ),
    }


def save(name, data):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / (name + ".json")).write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )


def series(name, speed=0.802, *, ratio=PRIMARY_RATIO, trace=None):
    d, _ = launch.setup()
    row = orbit(speed)
    runs = []
    for steps in (32768, 65536, 131072, 262144, 524288):
        if name.startswith("expansion"):
            r = launch.forward(row, True, 0, steps, resonator=spring(d, ratio))
        else:
            if trace is not None:
                trace.clear()
            r = contraction(
                row, steps, control=name == "static", ratio=ratio, trace=trace
            )
        launch.report(name, r)
        runs.append(r)
        if len(runs) > 1:
            delta = launch.distance(*runs[-2:])
            if delta < 0.005 and r["errors"][1] < 1e-8 and r["errors"][2] < 2e-5:
                data = {"speed": speed, "last_change": delta, "runs": runs}
                if trace is None:
                    save(name, data)
                return data
    raise RuntimeError("unresolved " + name)


def independent(ratio=PRIMARY_RATIO, name="continuous", *, phase=None):
    row = orbit(0.802)
    d, rim = launch.setup()
    result = launch.reference(
        row,
        d,
        rtol=1e-9,
        rim=rim,
        real_network=True,
        resonator=spring(d, ratio),
        source_phase=launch.transport(row)["source_phase"] if phase is None else phase,
    )
    save(name, result)


if __name__ == "__main__":
    series("primary")
    series("expansion")
    series("static")
    for speed in (0.796, 0.808):
        series(f"speed_{int(1000 * speed)}", speed)
    independent()
