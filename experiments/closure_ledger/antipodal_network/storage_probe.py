"""Replay the registered cases, matched controls and diagnostics."""

import json
from dataclasses import replace

import numpy as np

from .reciprocal_storage import INTERNAL, OUT, Design, evolve, gate, orbit, pm, wave


def assess(pair):
    coarse, fine = pair
    v = fine["reunion"]
    change = max(
        abs(v[key] - coarse["reunion"][key])
        for key in ("stored", "A_ratio", "catch_ratio")
    )
    numerical = change < 0.005 and all(
        x < tol for x, tol in zip(fine["errors"], (1e-8, 1e-8, 2e-5), strict=True)
    )
    return dict(
        change=change,
        numerical=numerical,
        joint=gate(v),
        dwell=bool(fine["dwell_min"] >= 0.9),
    )


def save(name, data):
    (OUT / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    primary = orbit(0.802)
    registered = {}
    for speed in (0.802, 0.8015, 0.8025):
        row = orbit(speed)
        trace = []
        pair = [
            evolve(row, steps=n, trace=trace if speed == 0.802 and n == 32768 else None)
            for n in (16384, 32768)
        ]
        result = assess(pair)
        print(speed, result, pair[-1]["reunion"], pair[-1]["dwell_min"], flush=True)
        registered[str(speed)] = dict(orbit=row, runs=pair, assessment=result)
        if trace:
            names = [
                "eta",
                "source",
                "hard",
                "backward",
                "forward",
                "bright",
                "internal",
                "stored",
                "A_ratio",
                "catch_ratio",
            ]
            np.savetxt(
                OUT / "history.csv",
                [[r[k] for k in names] for r in trace],
                delimiter=",",
                fmt="%.11g",
                header=",".join(names),
                comments="",
            )
    save("returns.json", registered)

    controls = {}
    for key, des in [
        ("A_off", Design(convert=0, hard_shift=0, soft_shift=0)),
        ("catch_off", Design(catch=0)),
        ("mix_off", Design(mix=0)),
        ("no_bias", Design(bias=0)),
        ("original_widths", Design(hard_width=40, soft_width=8)),
        ("no_diagonals", Design(hard_shift=0, soft_shift=0)),
        ("internal", INTERNAL),
        ("internal_mix_off", replace(INTERNAL, mix=0)),
        ("wider_grid", Design(hard_span=144, soft_span=32)),
        ("soft_width_2", Design(soft_width=2)),
    ]:
        r = evolve(primary, des, steps=32768)
        controls[key] = r
        print(
            key,
            r["reunion"]["stored"],
            r["reunion"]["A_ratio"],
            r["reunion"]["catch_ratio"],
            r["dwell_min"],
            flush=True,
        )
    save("controls.json", controls)
    base = []
    for g in (192, 4, 8, 16):
        case = wave.evolve(
            primary,
            steps=32768 if g == 192 else 16384,
            catch=g,
            aperture=pm.profiles(111)["array"],
        )
        base.append(case)
        print("array", g, case["reunion"]["stored"], flush=True)
    save("array.json", base)


if __name__ == "__main__":
    run()
