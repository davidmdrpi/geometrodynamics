"""Reciprocal angular deformation and scalar scattering on the Alice neck."""

import ctypes as ct
import json
import subprocess
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import nonlinear_waist as waist

OUT = waist.OUT.parent / "20261219_quadrupole"
NAMES = [
    "time",
    "min_r",
    "min_mean",
    "min_Z_over_h",
    "waist_min",
    "waist_mean",
    "waist_2",
    "waist_4",
    "rim_1",
    "rim_3",
    "rim_5",
    "surface",
    "scalar",
    "work",
    "balance",
    "margin",
    "speed",
]


@lru_cache(maxsize=1)
def library():
    with TemporaryDirectory() as folder:
        lib = Path(folder) / "quadrupole.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                Path(__file__).with_name("quadrupole_step.cpp"),
                "-o",
                lib,
            ],
            check=True,
        )
        obj = ct.CDLL(str(lib))
        obj.quadrupole.argtypes = (
            [ct.c_int] * 4
            + [ct.c_double] * 2
            + [ct.c_int] * 3
            + [ct.c_void_p] * 2
            + [ct.c_int]
            + [ct.c_void_p] * 2
        )
        obj.quadrupole.restype = ct.c_int
        return obj


def evolve(
    n,
    fixed,
    drive,
    modes=2,
    *,
    panels=None,
    end=25,
    refine=1,
    reverse=False,
    root=False,
    diagnostics=False,
):
    """Evolve with the original or square-root neck action.

    By default return samples, status, and optional reversal error.
    With diagnostics return samples, status, rejected state, and an array
    of running X extrema, slope roughness, dense X extrema and chart flag.
    The dense scan reads output states without changing integration.
    """
    if panels is None:
        panels = 2 * modes
    if (
        modes not in (1, 2, 3, 4, 5)
        or n < 4
        or panels < 2 * modes
        or refine < 1
        or end < 0.01
        or (reverse and end <= 2)
    ):
        raise ValueError("invalid angular or temporal grid")
    count = round(end * 100) + 1
    stride = int(np.ceil(n / 18)) * refine
    rows = np.full((count, len(NAMES)), np.nan)
    echo = ct.c_double()
    event = np.full(14, np.nan) if diagnostics else None
    trace = np.full((count, 6), np.nan) if diagnostics else None
    status = library().quadrupole(
        modes,
        n,
        fixed,
        panels,
        waist.carrier(),
        drive,
        count,
        stride,
        reverse,
        rows.ctypes.data,
        ct.byref(echo),
        root,
        event.ctypes.data if diagnostics else None,
        trace.ctypes.data if diagnostics else None,
    )
    if status < 0:
        rows = rows[np.isfinite(rows[:, 0])]
    elif status != count:
        raise RuntimeError("missing time samples")
    if diagnostics:
        return rows, min(status, 0), event, trace[: len(rows)]
    return rows, min(status, 0), echo.value if reverse and status > 0 else None


def amplitude(fixed, level):
    return np.sqrt(level * waist.BARRIER / waist.calibration(fixed))


def jobs():
    for n, modes, panels, refine, levels in [
        (256, 5, 10, 1, (0.5, 1.0)),
        (64, 5, 20, 1, (0.5, 1.0)),
        (128, 2, 8, 1, (0.5,)),
        (128, 2, 4, 2, (0.5,)),
        (128, 5, 10, 1, (0.5, 1.0)),
        (128, 4, 8, 1, (0.5, 1.0)),
        (256, 2, 4, 1, (0.5, 1.0)),
        (256, 1, 2, 1, (0.5, 1.0)),
        (64, 5, 10, 1, (0.1, 0.5, 1.0, 2.0)),
        (64, 4, 8, 1, (0.1, 0.5, 1.0, 2.0)),
        (128, 2, 4, 1, waist.LEVELS),
        (128, 1, 2, 1, waist.LEVELS),
        (128, 3, 6, 1, (0.1, 0.5, 1.0, 2.0)),
        (64, 2, 4, 1, waist.LEVELS),
        (64, 1, 2, 1, waist.LEVELS),
        (64, 2, 8, 1, (0.1, 1.0, 2.0)),
        (64, 2, 4, 2, (0.1, 1.0, 2.0)),
        (64, 3, 6, 1, (0.1, 0.5, 1.0, 2.0)),
    ]:
        for level in levels:
            for fixed in (False, True):
                yield (n, fixed, level, modes, panels, refine)


def trial(job):
    n, fixed, level, modes, panels, refine = job
    j = amplitude(fixed, level)
    return evolve(
        n,
        fixed,
        j,
        modes,
        panels=panels,
        refine=refine,
        reverse=(n == 64 and modes == 2 and level == 0.1 and panels == 4),
    )


def summary(job, data, control):
    n, fixed, level, modes, panels, refine = job
    r, code, echo = data
    ref = control[0]
    count = min(len(r), len(ref))
    t = r[:count]
    j = t[:, 1].argmin()
    return {
        "n": n,
        "sector": "D" if fixed else "N",
        "level": level,
        "modes": modes,
        "panels": panels,
        "refine": refine,
        "stop": {0: "complete", -1: "chart", -2: "hyperbolicity", -3: "mass"}[code],
        "end": r[-1, 0],
        "echo": echo,
        "work_over_barrier": r[-1, 13] / waist.BARRIER,
        "peak_work_over_barrier": max(r[:, 13]) / waist.BARRIER,
        "relative_work_error": r[-1, 14] / r[-1, 13],
        "margin_at_last_sample": r[-1, 15],
        "max_normal_speed": r[-1, 16],
        "shared_end": t[-1, 0],
        "circular_min": min(ref[:count, 1]),
        "min_radius": t[j, 1],
        "minimum_time": t[j, 0],
        "axial_fraction": t[j, 3],
        "min_mean": min(t[:, 2]),
        "min_waist": min(t[:, 4]),
        "waist_mean_at_min": t[j, 5],
        "waist_2_at_min": t[j, 6],
        "waist_4_at_min": t[j, 7],
        "max_min_after": max(t[j:, 1]),
        "peak_oval": max(abs(t[:, 6])),
        "peak_surface_over_work": max(t[:, 11]) / r[-1, 13],
        "third_over_first": np.linalg.norm(t[:, 9]) / np.linalg.norm(t[:, 8]),
        "fifth_over_first": np.linalg.norm(t[:, 10]) / np.linalg.norm(t[:, 8]),
    }


def save(results):
    OUT.mkdir(exist_ok=True, parents=True)
    rows = []
    for job, data in results.items():
        n, fixed, level, modes, panels, refine = job
        control = results[(n, fixed, level, 1, 2, 1)]
        row = summary(job, data, control)
        rows.append(row)
        if (
            n == 128
            and level == 0.5
            and panels == 2 * modes
            and refine == 1
            and modes in (2, 5)
        ):
            wave = data[0]
            trace = np.column_stack([wave, control[0][: len(wave), 1]])
            np.savetxt(
                OUT / f"{row['sector']}_{modes}.csv",
                trace[::5],
                delimiter=",",
                fmt="%.10g",
                header=",".join(NAMES + ["circular_min_r"]),
            )
    (OUT / "response.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n"
    )


def main():
    from concurrent.futures import ThreadPoolExecutor

    library()
    for f in (False, True):
        waist.calibration(f)
    grid = list(jobs())
    with ThreadPoolExecutor(6) as pool:
        save(dict(zip(grid, pool.map(trial, grid), strict=True)))


if __name__ == "__main__":
    main()
