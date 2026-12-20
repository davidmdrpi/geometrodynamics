"""Live logarithmic reconstruction of the canonical throat."""

import ctypes as ct
import json
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

import numpy as np

from . import canonical_neck as cn

OUT = cn.OUT.parent / "20261220_log_neck"
FIELDS = cn.FIELDS + [
    "calls",
    "min_log_margin",
    "log_residual",
    "audit_residual",
    "peak_node",
    "peak_site",
    "radial_impulse",
    "quad_impulse",
    "waist_impulse",
    "waist_quad_impulse",
]


@lru_cache(maxsize=1)
def library():
    lib = cn.library()
    lib.log_neck.argtypes = (
        [ct.c_int] * 2
        + [ct.c_double] * 2
        + [ct.c_int] * 2
        + [ct.c_void_p, ct.c_double, ct.c_double, ct.c_int, ct.c_int]
        + [ct.c_void_p] * 3
    )
    lib.log_neck.restype = ct.c_int
    return lib


def gauss(order):
    x, w = np.polynomial.legendre.leggauss(max(1, order))
    return np.column_stack(((x + 1) / 2, w / 2))


def evolve(
    n, fixed, drive, *, order=10, cut=5e-5, refine=1, end=25, depth=4, promotion=0.06
):
    """Use order zero to keep the finest uniform rule as a matched control."""
    if not (
        4 <= n <= 1024
        and 1 <= refine <= 32
        and 0.01 <= end <= 100
        and (order == 0 or 4 <= order <= 64)
        and 1e-6 <= cut <= 0.001
        and 1 <= depth <= 6
        and 0 < promotion < 1
        and np.isfinite(drive)
    ):
        raise ValueError("invalid layer parameters")
    rule = gauss(order)
    count = round(end * 100) + 1
    stride = int(np.ceil(n / 18)) * refine
    rows = np.full((count, len(cn.FIELDS)), np.nan)
    extra = np.full((count, len(FIELDS) - len(cn.FIELDS)), np.nan)
    fail = np.zeros(3)
    code = library().log_neck(
        n,
        fixed,
        cn.q.waist.carrier(),
        drive,
        depth,
        order,
        rule.ctypes.data,
        cut,
        promotion,
        count,
        stride,
        rows.ctypes.data,
        extra.ctypes.data,
        fail.ctypes.data,
    )
    keep = np.isfinite(rows[:, 0])
    return np.column_stack((rows[keep], extra[keep])), code, fail


def patch(record, order=10, cut=5e-5):
    """Return log margin, excess, velocities and three nodal load vectors."""
    n, i = record["n"], record["node"]
    data = np.r_[
        np.asarray(record["state"]).ravel(), np.asarray(record["slopes"]).ravel()
    ]
    if not (
        0 <= i < n <= 1024
        and 1e-6 <= cut <= 0.001
        and not (i == 0 and record["sector"] == "D")
        and np.shape(record["state"]) == (3, 10)
        and np.shape(record["slopes"]) == (2 if i else 1, 10)
        and np.isfinite(data).all()
        and data.size == (50 if i else 40)
        and (order == 0 or 4 <= order <= 64)
    ):
        raise ValueError("invalid peak state")
    data = np.ascontiguousarray(data, dtype=float)
    result = np.zeros(42)
    rule = gauss(order)
    fun = library().log_patch
    fun.argtypes = [ct.c_int] * 3 + [ct.c_void_p, ct.c_double, ct.c_void_p, ct.c_void_p]
    code = fun(n, i, order, rule.ctypes.data, cut, data.ctypes.data, result.ctypes.data)
    if code:
        raise RuntimeError(f"peak inversion stopped with status {code}")
    return result


def jobs():
    """Paired N and D trajectories. Keep all numerical sensitivities separate."""
    for fixed in (False, True):
        for n, refine in [(64, 1), (128, 1), (128, 2)]:
            for order in (0, 10):
                yield n, fixed, refine, order, 5e-5, 25, 4, 0.06
        for n in (64, 128):
            yield n, fixed, 1, 16, 2.5e-5, 5.3, 4, 0.06
            for promotion in (0.24, 0.6):
                yield n, fixed, 1, 10, 5e-5, 5.3, 4, promotion
        for n, refine in [(128, 2), (256, 1)]:
            yield n, fixed, refine, 10, 5e-5, 5.3, 4, 0.6
        for n, depth in [(256, 4), (64, 1), (64, 2), (64, 3)]:
            yield n, fixed, 1, 10, 5e-5, 5.3, depth, 0.06
        yield 64, fixed, 2, 10, 5e-5, 5.3, 4, 0.06
        yield 128, fixed, 4, 10, 5e-5, 8, 4, 0.06


def trial(job):
    n, fixed, refine, order, cut, end, depth, promotion = job
    return evolve(
        n,
        fixed,
        cn.q.amplitude(fixed, 1),
        refine=refine,
        order=order,
        cut=cut,
        end=end,
        depth=depth,
        promotion=promotion,
    )


def summarize(rows):
    """Normalize each interval by actual work through its last sample."""
    w = rows[-1, 6]
    p = rows[rows[:, 33].argmax()]
    return {
        "end": rows[-1, 0],
        "work": w,
        "minimum_radius": min(rows[:, 1]),
        "min_log_margin": rows[-1, 30] if rows[-1, 29] else None,
        "peak_time": p[0],
        "peak_site": p[34],
        "peak_share": p[33] / w,
        "waist_at_peak": list(p[15:19] / w),
        "max_waist": list(rows[:, 15:19].max(axis=0) / w),
        "max_impulses": list(abs(rows[:, 35:39]).max(axis=0)),
        "raw_balance": max(abs(rows[:, 5] - rows[:, 6])) / w,
        "balance": max(abs(rows[:, 9])) / w,
        "jump": rows[-1, 7] / w,
        "variation": rows[-1, 8] / w,
        "angular_check": max(abs(rows[:, 24] - rows[:, 25])) / w,
        "calls": int(rows[-1, 29]),
        "updates": int(rows[-1, 20]),
        "log_residual": rows[-1, 31],
        "audit_residual": max(rows[:, 32]),
    }


def difference(x, y):
    """Absolute sup differences between two trajectories at shared outputs."""
    stop = min(len(x), len(y))
    if stop == 0:
        return None
    x, y = x[:stop], y[:stop]
    np.testing.assert_allclose(x[:, 0], y[:, 0], atol=1e-12, rtol=0)
    d = np.max(abs(x - y), axis=0)
    scale = max(abs(y[:, 35]))
    crossing = np.flatnonzero(abs(x[:, 35] - y[:, 35]) > 0.01 * scale)
    return {
        "end": x[-1, 0],
        "min_r": d[1],
        "waist_mean": d[2],
        "waist_2": d[3],
        "rim_1": d[4],
        "work": d[6],
        "peak_node": d[33],
        "impulses": list(d[35:39]),
        "relative_radial": d[35] / scale if scale else None,
        "first_one_percent": x[crossing[0], 0] if scale and crossing.size else None,
    }


def save(results):
    OUT.mkdir(exist_ok=True, parents=True)
    report = []
    traces = []
    for job in jobs():
        n, fixed, refine, order, cut, end, depth, promotion = job
        rows, code, fail = results[job]
        record = {
            "n": n,
            "sector": "D" if fixed else "N",
            "refine": refine,
            "order": order,
            "cut": cut if order else None,
            "target": end,
            "depth": depth,
            "promotion": promotion,
            "drive": cn.q.amplitude(fixed, 1),
            "stop": code,
            "failure": list(fail) if code else None,
        }
        report.append(record)
        if len(rows) < 2 or rows[-1, 6] <= 0:
            continue
        record["early"] = summarize(rows[:531])
        if len(rows) >= 531:
            # Trapezoidal time mean on [4, 5.3], 130 equal intervals.
            zone = rows[400:531, 15:19]
            mean = (zone[:-1] + zone[1:]).mean(axis=0) / (2 * rows[530, 6])
            record["early"]["mean_waist"] = list(mean)
            if min(mean) > 0:
                record["early"]["waist_slopes"] = list(np.log2(mean[:-1] / mean[1:]))
        if end >= 8 and n == 128:
            record["through_8"] = summarize(rows[:801])
        if end == 25:
            record["whole"] = summarize(rows)
        # Reference for sensitivity runs is the default live grid at the
        # same axial resolution. For primary live runs use matched controls.
        refs = {}
        if end == 25 and order:
            refs["uniform"] = results[n, fixed, refine, 0, cut, end, depth, promotion][
                0
            ]
        if n <= 128 and (refine > 1 or end == 5.3):
            refs["standard"] = results[
                n, fixed, 1, 10 if order else 0, 5e-5, 25, 4, 0.06
            ][0]
        if n == 256 and promotion == 0.6:
            refs["standard"] = results[n, fixed, 1, 10, cut, end, depth, 0.06][0]
        if promotion == 0.6 and n <= 128:
            refs["intermediate"] = results[n, fixed, 1, 10, cut, end, depth, 0.24][0]
            if refine == 2:
                refs["earlier"] = results[n, fixed, 1, 10, cut, end, depth, 0.6][0]
        if refine == 4:
            refs["half_step"] = results[128, fixed, 2, 10, cut, 25, depth, promotion][0]
        for key, ref in refs.items():
            record["early"][key] = difference(rows[:531], ref[:531])
            if "through_8" in record:
                record["through_8"][key] = difference(rows[:801], ref[:801])
            if end == 25:
                record["whole"][key] = difference(rows, ref)
        if order == 10 and promotion == 0.6 and depth == 4 and refine == 1:
            b = rows[400:531]
            traces.append(
                np.column_stack(
                    (
                        np.full(len(b), n),
                        np.full(len(b), int(fixed)),
                        b[:, [0, 1, 33, 34, 15, 16, 17, 18, 35]],
                        np.full(len(b), rows[-1, 6]),
                    )
                )
            )
    (OUT / "evolution.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    if traces:
        np.savetxt(
            OUT / "peaks.csv",
            np.vstack(traces),
            delimiter=",",
            fmt="%.11g",
            header="n,fixed,time,min_r,peak_node,peak_site,e8,e16,e32,e64,radial_impulse,work",
            comments="",
        )


def main():
    library()
    for fixed in (False, True):
        cn.q.amplitude(fixed, 1)
    grid = list(jobs())
    with ThreadPoolExecutor(6) as pool:
        save(dict(zip(grid, pool.map(trial, grid))))


if __name__ == "__main__":
    main()
