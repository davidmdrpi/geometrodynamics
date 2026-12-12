"""Reproduce the fixed rim law, both calibrations and the real-force check."""

import json

import numpy as np

from . import rim_force as r
from .reciprocal_storage import evolve, orbit


def save(name, obj):
    r.OUT.mkdir(exist_ok=True, parents=True)
    (r.OUT / (name + ".json")).write_text(
        json.dumps(obj, allow_nan=False, indent=2) + "\n"
    )


def run(
    speed=0.802,
    count=64,
    steps=32768,
    panels=2048,
    *,
    static=False,
    real_force=False,
    phase=0.0,
):
    row = orbit(speed)
    rim = r.force(count, panels, static=static, real_force=real_force)
    result = evolve(row, r.h.balanced(), steps, rim=rim, source_phase=phase)
    v = result["reunion"]
    record = {
        "speed": speed,
        "count": count,
        "steps": steps,
        "panels": panels,
        "static": static,
        "real_force": real_force,
        "compliance": r.compliance(rim).tolist(),
        "norm": np.linalg.norm(rim.g),
        "reunion": v,
        "dwell": result["dwell_min"],
        "errors": result["errors"],
        "joint": result["joint"],
        "end": result["after"]["eta"],
        "residual": v["catch_ratio"] - v["stored"] * 111 / abs(row["soft_j"]),
    }
    if phase:
        record["source_phase"] = phase
    print(
        speed,
        count,
        steps,
        panels,
        static,
        real_force,
        [
            round(float(v[k]), 7)
            for k in (
                "stored",
                "A_ratio",
                "catch_ratio",
                "low",
                "high",
                "overtones",
                "action",
            )
        ],
        round(float(record["dwell"]), 7),
        record["errors"],
        flush=True,
    )
    return record


def primary():
    records = [run(count=n, steps=16384) for n in (1, 2, 4, 8, 16, 32, 64)]
    records.extend(
        [
            run(),
            run(panels=4096),
            run(count=128, panels=4096),
            run(count=128, panels=4096, steps=65536),
        ]
    )
    save("primary", records)


def controls():
    results = []
    for law in (
        {"real_force": True},
        {"static": True},
        {"static": True, "real_force": True},
    ):
        results.extend(
            [run(steps=16384, **law), run(**law), run(count=128, panels=4096, **law)]
        )
    save("controls", results)


def comparisons():
    save(
        "speeds",
        [run(speed=s, steps=n) for s in (0.796, 0.808, 0.812) for n in (16384, 32768)],
    )


if __name__ == "__main__":
    primary()
    controls()
    comparisons()
