"""Canonical evolution and adaptive angular integration of a square-root neck."""

import ctypes as ct
import subprocess
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import quadrupole as q

OUT = q.OUT.parent / "20261220_canonical_neck"
FIELDS = [
    "time",
    "min_r",
    "waist_mean",
    "waist_2",
    "rim_1",
    "energy",
    "work",
    "jump",
    "variation",
    "balance",
    "gap",
    "running_gap",
    "peak",
    "peak_z",
    "peak_angle",
    "e8",
    "e16",
    "e32",
    "e64",
    "panels",
    "updates",
    "residual",
    "iterations",
    "rim_velocity",
    "audit_excess",
    "excess",
    "peak_panels",
    "audit_e8",
    "dual_calls",
]


@lru_cache(maxsize=1)
def library():
    with TemporaryDirectory() as folder:
        lib = Path(folder) / "canonical.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                Path(__file__).with_suffix(".cpp"),
                "-o",
                lib,
            ],
            check=True,
        )
        obj = ct.CDLL(str(lib))
        obj.canonical.argtypes = (
            [ct.c_int] * 3 + [ct.c_double] * 2 + [ct.c_int] * 5 + [ct.c_void_p] * 2
        )
        obj.canonical.restype = ct.c_int
        return obj


def evolve(
    n, fixed, drive, modes=5, *, refine=1, depth=4, end=25, panels=None, audit=8
):
    if panels is None:
        panels = 2 * modes
    if (
        modes not in (3, 5, 7)
        or not 4 <= n <= 4096
        or not 2 * modes <= panels <= 128
        or not 0 <= depth <= 6
        or not 1 <= refine <= 64
        or not 0.01 <= end <= 100
        or audit not in (2, 4, 8, 16)
        or not np.isfinite(drive)
    ):
        raise ValueError("invalid canonical grid or drive")
    stride = int(np.ceil(n / 18)) * refine
    count = round(end * 100) + 1
    rows = np.full((count, len(FIELDS)), np.nan)
    failure = np.zeros(3)
    code = library().canonical(
        modes,
        n,
        fixed,
        q.waist.carrier(),
        drive,
        panels,
        panels << depth,
        audit,
        count,
        stride,
        rows.ctypes.data,
        failure.ctypes.data,
    )
    return rows[np.isfinite(rows[:, 0])], code, failure


def trial(job):
    n, fixed, k, refine, depth = job
    return evolve(n, fixed, q.amplitude(fixed, 1), k, refine=refine, depth=depth)


def jobs():
    for n, k, refine, depth in [
        (128, 5, 1, 4),
        (128, 5, 1, 0),
        (64, 5, 1, 4),
        (64, 5, 1, 0),
        (64, 5, 2, 4),
        (64, 3, 1, 4),
        (64, 7, 1, 4),
    ]:
        for fixed in (False, True):
            yield n, fixed, k, refine, depth


def controls():
    yield 128, False, 5, 2, 4
    yield 128, True, 5, 2, 4
    yield 128, False, 5, 2, 0
    yield 128, False, 5, 4, 0


def focused():
    # Exploratory checks around the first sharp peak.
    for fixed in (False, True):
        for depth in (1, 2, 3, 5):
            yield 64, fixed, 5, 1, depth
        yield 128, fixed, 5, 2, 4
        yield 256, fixed, 5, 1, 4


def early(job):
    n, fixed, k, refine, depth = job
    return evolve(
        n, fixed, q.amplitude(fixed, 1), k, refine=refine, depth=depth, end=5.3
    )


def measures(rows):
    """Use one time window and the actual work of this pulse."""
    w = rows[-1, 6]
    k = rows[:, 12].argmax()
    audit = (rows[:, 24] - rows[:, 25]) / w
    return {
        "end": rows[-1, 0],
        "minimum_radius": min(rows[:, 1]),
        "work": w,
        "work_over_barrier": w / q.waist.BARRIER,
        "balance_over_work": max(abs(rows[:, 9])) / w,
        "jump_over_work": rows[-1, 7] / w,
        "variation_over_work": rows[-1, 8] / w,
        "raw_imbalance_over_work": max(abs(rows[:, 5] - rows[:, 6])) / w,
        "angular_discrepancy_over_work": max(abs(audit)),
        "gap": rows[-1, 11],
        "peak": rows[k, 12],
        "peak_time": rows[k, 0],
        "peak_z": rows[k, 13],
        "peak_degrees": rows[k, 14],
        "peak_panels": int(rows[k, 26]),
        "audit_change_at_peak_over_work": audit[k],
        "peak_zone_fractions": list(np.max(rows[:, 15:19], axis=0) / w),
        "zone_fractions_at_peak": list(rows[k, 15:19] / w),
        "audit_e8_at_peak_over_work": rows[k, 27] / w,
        "max_panels": int(rows[-1, 19]),
        "updates": int(rows[-1, 20]),
        "residual": rows[-1, 21],
        "iterations": int(rows[-1, 22]),
        "dual_calls": int(rows[-1, 28]),
    }


def describe(job, data):
    n, fixed, k, refine, depth = job
    rows, code, fail = data
    out = {
        "n": n,
        "sector": "D" if fixed else "N",
        "modes": k,
        "refine": refine,
        "initial_panels": 2 * k,
        "cap": (2 * k) << depth,
        "depth": depth,
        "force": q.amplitude(fixed, 1),
        "stop": {
            0: "complete",
            1: "radius",
            2: "factorization",
            3: "momentum",
            4: "angular",
            5: "dual",
        }[code],
    }
    if code:
        out["failed_time"] = fail[0]
        out["failed_node"] = int(fail[1])
        if code == 4:
            out["failed_gap"] = fail[2]
    out.update(measures(rows))
    out["first_5_30"] = measures(rows[:531])
    return out


def save(results, short):
    import json

    OUT.mkdir(parents=True, exist_ok=True)
    report = {
        "primary": [describe(job, results[job]) for job in jobs()],
        "time_controls": [describe(job, results[job]) for job in controls()],
        "short_checks": [describe(job, short[job]) for job in focused()],
    }
    for job in jobs():
        n, fixed, _, _, depth = job
        if n == 128 and depth:
            r = results[job][0]
            key = "D" if fixed else "N"
            # Retain every output near the sharp features, then thin quiet intervals.
            use = (np.arange(len(r)) % 10 == 0) | (r[:, 12] > 5)
            np.savetxt(
                OUT / f"{key}.csv",
                r[use],
                fmt="%.10g",
                delimiter=",",
                header=",".join(FIELDS),
            )
    (OUT / "momentum.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


def main():
    from concurrent.futures import ThreadPoolExecutor

    library()
    for fixed in (False, True):
        q.amplitude(fixed, 1)
    long_grid = [*controls(), *jobs()]
    short_grid = list(focused())
    with ThreadPoolExecutor(6) as pool:
        full = dict(zip(long_grid, pool.map(trial, long_grid), strict=True))
        short = dict(zip(short_grid, pool.map(early, short_grid), strict=True))
    save(full, short)


if __name__ == "__main__":
    main()
