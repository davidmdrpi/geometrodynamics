"""Pulse-driven axisymmetric waist, including reciprocal scalar scattering."""

import ctypes as ct
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import brentq

from . import converter_resonance as scalar

OUT = scalar.OUT.parent / "20261219_nonlinear_waist"
A = np.sin(1) ** 2
R = np.sin(1)
H = A * scalar.L
LEVELS = (0.01, 0.1, 0.5, 1.0, 2.0)


def floor(c):
    return 2 * H * c + R * np.sqrt(R * R - c * c) - c * c * np.arccosh(R / c)


THIN = brentq(lambda c: c * np.arccosh(R / c) - H, 0.01, 0.4)
BARRIER = floor(THIN) - floor(A)


def bound(energy):
    if energy >= BARRIER:
        return None
    if energy <= 0:
        return A
    return brentq(lambda c: floor(c) - floor(A) - energy, THIN, A)


@lru_cache(maxsize=1)
def carrier():
    return (
        scalar.rim_force.calibration()[0] * scalar.CARRIER / scalar.encounter()["rate"]
    )


@lru_cache(maxsize=1)
def library():
    with TemporaryDirectory() as folder:
        lib = Path(folder) / "waist.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                Path(__file__).with_name("waist_step.cpp"),
                "-o",
                lib,
            ],
            check=True,
        )
        return ct.CDLL(str(lib))


@lru_cache(maxsize=1)
def kernel():
    fun = library().evolve_waist
    fun.argtypes = (
        [ct.c_int] * 3 + [ct.c_double] * 3 + [ct.c_int] * 3 + [ct.c_void_p] * 3
    )
    fun.restype = ct.c_int
    return fun


def evolve(
    n, fixed, drive, *, frozen=False, end=25, refine=1, reverse=False, snapshots=False
):
    """Return time samples including t=0. A negative status censors the run."""
    stride = int(np.ceil(n / 10)) * refine
    count = round(end * 100) + 1
    if (
        not isinstance(n, int)
        or not isinstance(refine, int)
        or n < 2
        or stride < 1
        or count < 2
        or (reverse and end < 2.01)
    ):
        raise ValueError("invalid grid or reversal")
    rows = np.full((count, 11), np.nan)
    frames = np.empty((count, n + 1)) if snapshots else None
    echo = ct.c_double()
    code = kernel()(
        n,
        fixed,
        frozen,
        carrier(),
        drive,
        0.01 / stride,
        (count - 1) * stride,
        stride,
        reverse,
        rows.ctypes.data,
        frames.ctypes.data if snapshots else None,
        ct.byref(echo),
    )
    if code < 0:
        rows = rows[np.isfinite(rows[:, 0])]
        if snapshots:
            frames = frames[: len(rows)]
    elif code != count:
        raise RuntimeError("incomplete integration")
    return rows, min(0, code), echo.value if reverse and code > 0 else None, frames


@lru_cache(maxsize=2)
def calibration(fixed):
    rows, status, _, _ = evolve(512, fixed, 1.0, frozen=True, end=2)
    if status:
        raise RuntimeError("linear calibration failed")
    return rows[-1, 6]


def grid(n, fixed, refine=1, levels=LEVELS):
    """Linear reference and coupled traces. Pulse normalization is common across grids."""
    unit = calibration(fixed)
    linear, status, _, _ = evolve(n, fixed, 0.1, refine=refine, frozen=True)
    if status:
        raise RuntimeError("frozen trajectory failed")
    runs = []
    for level in levels:
        drive = np.sqrt(level * BARRIER / unit)
        rows, status, echo, _ = evolve(
            n, fixed, drive, refine=refine, reverse=(level == 0.1)
        )
        ref = linear[: len(rows), 3] * (drive / 0.1)
        runs.append((level, drive, rows, status, echo, ref))
    return runs


def summary(level, drive, t, status, echo, ref=None):
    after = t[:, 0] >= 2
    late = t[t[:, 0] >= 20, 1]
    work = t[-1, 6]
    j = np.argmin(t[:, 1])
    return {
        "level": level,
        "drive": drive,
        "stop": {0: "complete", -1: "chart", -2: "hyperbolicity", -3: "mass"}[status],
        "last_sample": t[-1, 0],
        "work_over_barrier": work / BARRIER,
        "peak_sampled_work_over_barrier": max(t[:, 6]) / BARRIER,
        "floor_from_sampled_work": bound(max(t[:, 6])),
        "minimum_anywhere": t[-1, 10],
        "sampled_waist_min": t[j, 1],
        "min_time": t[j, 0],
        "max_after_min": max(t[j:, 1]),
        "late_range": [min(late), max(late)] if not status else None,
        "peak_material_over_work": max(t[:, 4]) / work,
        "end_material_over_work": t[-1, 4] / work,
        "relative_energy_error": t[-1, 7] / work,
        "min_margin": t[-1, 8],
        "max_normal_speed": t[-1, 9],
        "reversal_error": echo,
        "relative_rim_change": np.linalg.norm(t[after, 3] - ref[after])
        / np.linalg.norm(ref[after])
        if ref is not None
        else None,
    }


def compute(job):
    n, fixed, refine = job
    key = "D" if fixed else "N"
    if n <= 256:
        trials = grid(n, fixed, refine)
        if n == 256:
            for level, _, rows, _, _, ref in trials:
                np.savetxt(
                    OUT / f"{key}_{level:g}.csv",
                    np.column_stack([rows, ref])[::5],
                    fmt="%.10g",
                    delimiter=",",
                    header="t,waist,min_radius,rim,material,scalar,work,max_balance_error,min_margin,max_normal_speed,running_min_radius,frozen_rim",
                )
    else:
        # Spatial refinement of the highest drives only.
        trials = []
        for level in [1.0, 2.0] if n == 512 else [2.0]:
            drive = np.sqrt(level * BARRIER / calibration(fixed))
            rows, status, echo, _ = evolve(n, fixed, drive)
            trials.append((level, drive, rows, status, echo))
    return {
        "n": n,
        "parity": key,
        "refine": refine,
        "runs": [summary(*args) for args in trials],
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    info = {
        "rest": A,
        "thin": THIN,
        "barrier": BARRIER,
        "carrier": carrier(),
        "end_pulse": 8 * np.pi / carrier(),
        "unit_work_N_D": [calibration(False), calibration(True)],
    }
    jobs = [
        (n, f, r)
        for n, r in [(1024, 1), (512, 1), (256, 1), (128, 2), (128, 1), (64, 1)]
        for f in (False, True)
    ]
    with ThreadPoolExecutor(6) as pool:
        info["results"] = list(pool.map(compute, jobs))
    (OUT / "response.json").write_text(
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
