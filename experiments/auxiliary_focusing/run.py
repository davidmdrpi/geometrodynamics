"""Apply the geometric inequalities and extend the positive cases to the velocity fold."""
import argparse
import json
from pathlib import Path

import numpy as np

from experiments.core_screen.gravity import cases, opening
from experiments.palatini.score import read
from geometrodynamics.bulk.palatini_core import Palatini
from .fold import Fold, Sheet

HERE = Path(__file__).resolve().parent
TARGET = .05


def measure():
    p, _ = opening.setup()
    results = []
    for i, (entry, eps) in enumerate(cases()):
        if eps < 0:
            continue
        m, y = Palatini.project(p, entry, eps)
        sheet = Sheet.from_entry(m, m.diagnostics(y))
        time, _, distance, _ = sheet.budgets()
        row = dict(index=i, grid=entry["grid"], eps=eps, time=time, distance=distance,
                   threshold=distance/TARGET)
        if eps:
            for label in ("base", "fine"):
                out = row[label] = Fold(m).solve(y, label == "fine")
                end = out["end"]
                print(i, label, end["ratio"], end["radius"], end["elapsed"], end["forcing"],
                      out["max_error"], out["max_drift"], [t["radius"] for t in out["turns"]],
                      flush=True)
        print(i, time, distance, flush=True)
        results.append(row)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(json.dumps(measure(), indent=2, allow_nan=False)+"\n")
