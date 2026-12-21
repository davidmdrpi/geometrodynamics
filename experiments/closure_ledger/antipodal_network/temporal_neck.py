"""Separate embedded time error from the timing of angular rule changes."""

import ctypes as ct
import json
from concurrent.futures import ThreadPoolExecutor
from functools import cache, lru_cache
from math import factorial

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.optimize import brentq

from . import log_neck as log

OUT = log.OUT.parent / "20261220_temporal_neck"
FIELDS = log.FIELDS + [
    "accepted",
    "rejected",
    "splits",
    "switches",
    "min_step",
    "max_step",
    "max_ratio",
    "max_width",
]


@lru_cache(maxsize=1)
def library():
    lib = log.library()
    lib.temporal_neck.argtypes = (
        [ct.c_int] * 2
        + [ct.c_double] * 2
        + [ct.c_void_p, ct.c_double, ct.c_double, ct.c_double, ct.c_int]
        + [ct.c_void_p] * 4
    )
    lib.temporal_neck.restype = ct.c_int
    return lib


def evolve(n, fixed, drive, *, end=25, tolerance=1e-5, bracket=1e-6, cap_factor=0.4):
    """Bracket is the maximum attempted step allowed to trigger a promotion."""
    if not (
        4 <= n <= 1024
        and np.isfinite(drive)
        and 0.01 <= end <= 100
        and 1e-10 <= tolerance <= 0.01
        and 1e-10 <= bracket <= 1
        and 0.01 <= cap_factor <= 0.8
    ):
        raise ValueError("invalid temporal parameters")
    count = round(end * 100) + 1
    rule = log.gauss(10)
    rows = np.full((count, len(log.cn.FIELDS)), np.nan)
    extra = np.full((count, len(log.FIELDS) - len(log.cn.FIELDS)), np.nan)
    stats = np.full((count, len(FIELDS) - len(log.FIELDS)), np.nan)
    failure = np.zeros(3)
    code = library().temporal_neck(
        n,
        fixed,
        log.cn.q.waist.carrier(),
        drive,
        rule.ctypes.data,
        tolerance,
        bracket,
        cap_factor,
        count,
        rows.ctypes.data,
        extra.ctypes.data,
        stats.ctypes.data,
        failure.ctypes.data,
    )
    return np.column_stack((rows, extra, stats))[np.isfinite(rows[:, 0])], code, failure


def trial(job):
    n, fixed, end, tol, width, cap = job
    return evolve(
        n,
        fixed,
        log.cn.q.amplitude(fixed, 1),
        end=end,
        tolerance=tol,
        bracket=width,
        cap_factor=cap,
    )


GRIDS = [(64, 25), (128, 8), (256, 5.3)]
TOLERANCES = [1e-4, 1e-5, 1e-6]
WIDTH = 1e-6


def jobs():
    for n, end in GRIDS:
        for fixed in (False, True):
            for tol in TOLERANCES:
                yield n, fixed, end, tol, WIDTH, 0.8
            for width in (1.0, 1e-7):
                yield n, fixed, end, TOLERANCES[-1], width, 0.8
            if n <= 128:
                yield n, fixed, end, TOLERANCES[-1], WIDTH, 0.4
            if n == 64:
                # Additional checks after seeing drift on the two coarsest runs.
                for tol, width in [(1e-7, WIDTH), (1e-8, WIDTH), (1e-8, 1e-7)]:
                    yield n, fixed, end, tol, width, 0.8


def amplification(y):
    """Modulus of the accepted DP5 polynomial at i*y."""
    z = 1j * y
    return abs(sum(z**j / factorial(j) for j in range(6)) + z**6 / 600)


@cache
def linear_check(n, fixed):
    """Fastest winding-nine scalar mode of the lumped resting mesh."""
    waist = log.cn.q.waist
    dz = waist.H / n
    db = (np.pi / 2 - 1) / n
    r = np.r_[
        waist.A * np.cosh(np.arange(n + 1) * dz / waist.A),
        np.sin(1 + np.arange(1, n + 1) * db),
    ]
    # Element arclengths of the neck graph followed by the spherical band.
    ds = np.r_[np.hypot(dz, np.diff(r[: n + 1])), np.full(n, db)]
    length = (np.r_[0, ds] + np.r_[ds, 0]) / 2
    mass = r * length
    edge = (r[1:] + r[:-1]) / (2 * ds)
    diag = np.r_[0, edge] + np.r_[edge, 0] + 9**2 * length / r
    off = -edge / np.sqrt(mass[1:] * mass[:-1])
    j = int(fixed)
    last = 2 * n - j
    omega = np.sqrt(
        eigvalsh_tridiagonal(
            (diag / mass)[j:], off[j:], select="i", select_range=(last, last)
        )[0]
    )
    boundary = brentq(lambda y: amplification(y) - 1, 0.9, 1.1)
    return omega, boundary


def summarize(rows):
    r = log.summarize(rows)
    for j in range(len(log.FIELDS), len(FIELDS)):
        r[FIELDS[j]] = rows[-1, j]
    return r


def waist(rows):
    """Fixed physical widths, 130 equal output intervals after the drive."""
    zone = rows[400:531, 15:19]
    mean = (zone[1:] + zone[:-1]).mean(axis=0) / (2 * rows[530, 6])
    return {"mean": list(mean), "slopes": list(np.log2(mean[:-1] / mean[1:]))}


def changes(x, y):
    """Shared time samples only, with y setting the impulse scale."""
    out = log.difference(x, y)
    if out is not None:
        count = min(len(x), len(y))
        for name, k in [("impulse_time", 35), ("radius_time", 1)]:
            out[name] = x[abs(x[:count, k] - y[:count, k]).argmax(), 0]
    return out


def passed(coarse, fine, event):
    """Require two contracting differences and a separate event check."""
    return bool(
        fine["relative_radial"] < min(0.01, coarse["relative_radial"])
        and fine["min_r"] < min(0.001, coarse["min_r"])
        and event["relative_radial"] < 0.01
        and event["min_r"] < 0.001
    )


def compare_window(n, fixed, stop, pairs):
    limit = round(100 * stop) + 1
    row = {"n": n, "sector": "D" if fixed else "N", "end": stop}
    for name, (x, y) in pairs.items():
        row[name] = changes(x[:limit], y[:limit])
    required = ("coarse", "fine", "event")
    complete = all(
        row[key]
        and row[key]["end"] >= stop - 1e-10
        and row[key]["relative_radial"] is not None
        for key in required
    )
    row["pass"] = passed(*(row[key] for key in required)) if complete else None
    return row


def prefix_trace(n, fixed, pairs):
    """Prefix maxima from all samples, relative to the full reference peak."""
    length = min(min(len(x), len(y)) for x, y in pairs.values())
    if not length:
        return None
    data = [
        np.full(length, n),
        np.full(length, int(fixed)),
        pairs["fine"][0][:length, 0],
    ]
    for x, y in pairs.values():
        scale = max(abs(y[:length, 35]))
        if not scale:
            return None
        data.append(np.maximum.accumulate(abs(x[:length, 35] - y[:length, 35])) / scale)
        data.append(np.maximum.accumulate(abs(x[:length, 1] - y[:length, 1])))
    return np.column_stack(data)[::10]


def report(results):
    runs = []
    for key in jobs():
        n, fixed, end, tol, width, cap = key
        x, code, fail = results[key]
        row = {
            "n": n,
            "sector": "D" if fixed else "N",
            "target": end,
            "tolerance": tol,
            "bracket": width,
            "cap_factor": cap,
            "stop": code,
            "failure": list(fail) if code else None,
        }
        if len(x) > 1 and x[-1, 6] > 0:
            row["result"] = summarize(x)
            omega, boundary = linear_check(n, fixed)
            # A mean step beyond the boundary implies at least one such
            # step in the interval. The converse need not hold.
            average = np.diff(x[:, 0]) / np.diff(x[:, 39])
            row["rest_mode"] = {
                "omega": omega,
                "boundary": boundary,
                "max_step_gain": amplification(x[-1, 44] * omega),
                "intervals_beyond": int(np.sum(average * omega > boundary)),
            }
        if len(x) >= 531:
            row["waist"] = waist(x)
            row["early"] = log.summarize(x[:531])
        runs.append(row)
    windows, extension, series = [], [], []
    for n, end in GRIDS:
        for fixed in (False, True):
            coarse, medium, fine = (
                results[n, fixed, end, t, WIDTH, 0.8][0] for t in TOLERANCES
            )
            tight = results[n, fixed, end, TOLERANCES[-1], 1e-7, 0.8][0]
            immediate = results[n, fixed, end, TOLERANCES[-1], 1.0, 0.8][0]
            pairs = {
                "coarse": (medium, coarse),
                "fine": (fine, medium),
                "event": (tight, fine),
                "immediate": (fine, immediate),
            }
            if n <= 128:
                pairs["cap"] = (
                    results[n, fixed, end, TOLERANCES[-1], WIDTH, 0.4][0],
                    fine,
                )
            for stop in (5.3, 8, 25):
                if stop <= end:
                    windows.append(compare_window(n, fixed, stop, pairs))
            trace = prefix_trace(
                n, fixed, {k: v for k, v in pairs.items() if k != "cap"}
            )
            if trace is not None:
                series.append(trace)
            if n == 64:
                extra = results[n, fixed, end, 1e-7, WIDTH, 0.8][0]
                finest = results[n, fixed, end, 1e-8, WIDTH, 0.8][0]
                check = results[n, fixed, end, 1e-8, 1e-7, 0.8][0]
                late = {
                    "coarse": (extra, fine),
                    "fine": (finest, extra),
                    "event": (check, finest),
                }
                for stop in (5.3, 8, 25):
                    extension.append(compare_window(n, fixed, stop, late))
    return {"runs": runs, "windows": windows, "extension": extension}, series


def save(results):
    OUT.mkdir(exist_ok=True, parents=True)
    data, series = report(results)
    (OUT / "temporal.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    header = "n,fixed,time,coarse_I,coarse_R,fine_I,fine_R,event_I,event_R,immediate_I,immediate_R"
    if series:
        np.savetxt(
            OUT / "history.csv",
            np.vstack(series),
            fmt="%.10g",
            delimiter=",",
            header=header,
            comments="",
        )


def main():
    library()
    for fixed in (False, True):
        log.cn.q.amplitude(fixed, 1)
    grid = list(jobs())
    with ThreadPoolExecutor(6) as pool:
        save(dict(zip(grid, pool.map(trial, grid))))


if __name__ == "__main__":
    main()
