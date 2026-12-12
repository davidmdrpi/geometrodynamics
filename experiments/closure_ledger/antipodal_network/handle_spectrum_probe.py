"""Independent spectrum check and sensitivity to higher resonances."""

from dataclasses import replace

import numpy as np

from . import handle_receiver as h
from .handle_receiver_probe import save, summarize
from .reciprocal_storage import evolve, orbit


def spectrum():
    a, _, _, _ = h.geometry()
    grid = {}
    for n in (128, 256, 512, 1024):
        f, p = h.modes(a, n)
        grid[str(n)] = [f.tolist(), p.tolist()]
    j = np.arange(87, 136)
    save(
        "spectrum.json",
        {
            "grid": grid,
            "shoot": [h.shoot(a, bc) for bc in (False, True)],
            "ceiling": [h.ceiling(j), h.ceiling(np.r_[j, -j])],
        },
    )
    overtones()


def overtones():
    a, r, w, u = h.geometry()
    row = orbit(0.802)
    results = {}
    designs = [
        ("balanced", h.balanced(), h.modes(1.0)[0].mean() / h.soft_line(row), 1.0)
    ]
    designs.extend(
        [
            ("localized", h.localized(), r / 2, a),
            ("primary", h.design(h.matrix(w, u)), r, a),
        ]
    )
    for name, des, scale, angle in designs:
        series = []
        for count in (2, 4, 8, 16):
            f, p = h.modes(angle, count=count)
            for law in ("fixed_norm", "fixed_low", "smooth"):
                weights = p * np.exp(-0.5 * (0.18 * f) ** 2) if law == "smooth" else p
                g = des.catch
                if law == "fixed_low":
                    g *= np.linalg.norm(p) / np.linalg.norm(p[:2])
                M = h.many_lines(f / scale, weights)
                run = evolve(row, replace(des, catch=g), 16384, receiver=M)
                record = {
                    "pairs": count,
                    "law": law,
                    "g": g,
                    "summary": summarize(run, row),
                }
                print(name, law, count, record["summary"], flush=True)
                series.append(record)
        results[name] = series
    for name, series in results.items():
        save("overtone_" + name + ".json", series)


if __name__ == "__main__":
    spectrum()
