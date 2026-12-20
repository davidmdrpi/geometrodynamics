"""Exploratory pole displacement with the same response at the carrier."""

import numpy as np

from .passive_converter import (
    CARRIER,
    OUT,
    contraction,
    independent,
    orbit,
    save,
    series,
)


def sweep():
    data = []
    for ratio in (np.sqrt(2), 2.0, 3.0, 4.0):
        trace = []
        case = series("sweep", ratio=ratio, trace=trace)
        data.append(dict(ratio=ratio, pole=CARRIER * ratio, **case))
        save("sweep", data)
        keys = (
            "eta",
            "auxiliary",
            "hard",
            "backward",
            "forward",
            "stored",
            "action",
            "A_kick",
        )
        np.savetxt(
            OUT / f"trace_{len(data)}.csv",
            [[x[k] for k in keys] for x in trace[::4] + [trace[-1]]],
            delimiter=",",
            header=",".join(keys),
            comments="",
            fmt="%.12g",
        )


def followup():
    # Exploratory endpoint of the sweep. Use all eight old phases without selection.
    independent(4.0, "continuous_high")
    series("expansion_high", ratio=4.0)
    row = orbit(0.802)
    scan = []
    for i in range(8):
        scan.append(contraction(row, 65536, ratio=4.0, phase=i * np.pi / 8))
        save("phase_high", scan)


def near_threshold():
    """Additional exploratory checks after the near miss at 3π/8."""
    row = orbit(0.802)
    phi = 3 * np.pi / 8
    independent(4.0, "continuous_near", phase=phi)
    data = []
    for ratio, phase in [(4.0, x) for x in (1.06, 1.08, 1.10, 1.12, 1.14)] + [
        (5.0, phi),
        (6.0, phi),
    ]:
        run = contraction(row, 32768, ratio=ratio, phase=phase)
        data.append({"ratio": ratio, "run": run})
    save("near", data)


if __name__ == "__main__":
    sweep()
    followup()
    near_threshold()
