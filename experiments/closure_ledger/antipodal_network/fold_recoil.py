"""Recheck recoil along the archived continuation, without fitting new phases."""

import json

import numpy as np

from . import source_only as so


def run():
    samples = np.loadtxt(so.OUT / "continuation.csv", delimiter=",").T
    left, right = so.load()[:2]
    points = [*samples, np.r_[left, so.RATIO], np.r_[right, so.RATIO]]
    for ratio in (4.002631, 4.0026318):
        for bounds in ((1.00541, 1.0123), (1.0123, 1.01938)):
            points.append(np.r_[so.interpolate(samples, ratio, bounds), ratio])
    rows = []
    for v in sorted(points, key=lambda a: a[-3]):
        x, ratio = v[:-1], v[-1]
        values = np.array([so.shot(x, n, ratio) for n in so.GRIDS])
        fine = so.weights(so.GRIDS) @ values
        coarse = so.weights(so.GRIDS[:-1]) @ values[:-1]
        diagnostic = so.diagnostics(fine)
        rows.append(
            {
                "phase": x[-2],
                "ratio": ratio,
                "square_norm": np.linalg.norm(so.square(fine)),
                "B_expansion": diagnostic["soft_ratio_expansion"],
                "B_last_change": abs(
                    diagnostic["soft_ratio_expansion"]
                    - so.diagnostics(coarse)["soft_ratio_expansion"]
                ),
            }
        )
    return rows


if __name__ == "__main__":
    (so.OUT / "fold_recoil.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
