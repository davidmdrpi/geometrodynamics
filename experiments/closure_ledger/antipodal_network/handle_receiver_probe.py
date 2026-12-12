"""Tests registered in docs/handle_receiver_protocol.md."""

import json
from dataclasses import replace

import numpy as np

from . import handle_receiver as h
from .reciprocal_storage import basis, evolve, orbit
from .storage_diagnostics import fraction
from .storage_probe import assess


def local(des):
    j, A, B, _ = basis(des)
    return [fraction(j, v) for v in (A[0], A[2], B[0], B[1])]


def summarize(r, row):
    v = r["reunion"]
    return {
        "stored": v["stored"],
        "A": v["A_ratio"],
        "B": v["catch_ratio"],
        "residual": v["catch_ratio"] - v["stored"] * 111 / abs(row["soft_j"]),
        "internal": v["internal"],
        "dwell": r["dwell_min"],
        "errors": r["errors"],
        "joint": r["joint"],
        "steps": r["steps"],
    }


def save(name, obj):
    h.OUT.mkdir(exist_ok=True, parents=True)
    (h.OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def primary():
    row = orbit(0.802)
    a, r, w, u = h.geometry()
    base = h.design(h.matrix(w, u))
    pair = [evolve(row, base, n) for n in (16384, 32768)]
    print("primary", assess(pair), summarize(pair[-1], row), flush=True)
    cases = {}
    for label, design in [
        ("torus", h.design(w[0] * np.eye(2))),
        ("displacement", h.design(h.matrix(w, u / np.sqrt(w)))),
    ] + [
        (str(f), replace(base, hard_width=4 * f, soft_width=f))
        for f in (1, 1.5, 2, 4, 8)
    ]:
        result = pair[-1] if label == "1" else evolve(row, design, 16384)
        cases[label] = {"summary": summarize(result, row), "local": local(design)}
        print(label, cases[label], flush=True)
    save(
        "geometry.json",
        {
            "angle": a,
            "scale": r,
            "omega": w.tolist(),
            "rim": u.tolist(),
            "runs": pair,
            "assessment": assess(pair),
            "cases": cases,
        },
    )


if __name__ == "__main__":
    primary()
