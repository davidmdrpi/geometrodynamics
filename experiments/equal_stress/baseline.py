"""Reproduce the failed starting discretization separately from the follow-up."""
import argparse
import json
from pathlib import Path

from .probe import monitor
from .run import ORIGINAL, baseline


def failed(root):
    out = []
    for path in sorted(root.glob("*.json")):
        if path.stem == "failures":
            continue
        row = json.loads(path.read_text())
        m = monitor(row)
        out.append(dict(case=row["case"], steps=ORIGINAL[row["n"]], **m))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    root = args.directory
    root.mkdir(parents=True)
    baseline(root, args.workers)
    (root/"failures.json").write_text(json.dumps(failed(root), allow_nan=False, indent=2)+"\n")
