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


def temporal():
    """Probe just the returning pulse without damping, at fixed spatial order."""
    from .grid import Compensated, Eighth
    from .run import Recorder, launch, Stop
    import numpy as np

    class FourthOrder(Recorder, Compensated):
        pass

    class EighthOrder(Recorder, Eighth):
        pass

    out = {}
    for method, steps in ((FourthOrder, 4), (EighthOrder, 2)):
        model = method(launch("matched", 1), 1536, radius=12, rate=0)
        model.trace = []
        model.optical = np.empty((6001, 2, model.n))
        try:
            model.integrate(1, 6001, steps)
        except Stop:
            pass
        trace = np.array(model.trace)
        out[method.__name__] = dict(end=trace[-1, 0], at_four=max(trace[800, 3:]),
                                    maximum=trace[:, 3:].max())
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
