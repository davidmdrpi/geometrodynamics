"""Compare canonical and common-cone neck actions under the same incident force."""

import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import quadrupole as q

OUT = q.OUT.parent / "20261219_stress_limit"
EVENT = [
    "time",
    "stage",
    "X",
    "element",
    "Z_over_h",
    "degrees",
    "r",
    "d2",
    "U",
    "W",
    "r_Z",
    "r_phi_over_r",
    "Phi_Z",
    "Phi_phi_over_r",
]


def jobs():
    for n, k, p, refine, levels in [
        (128, 5, 10, 1, (1, 2)),
        (128, 2, 4, 1, (0.5, 1, 2)),
        (64, 5, 10, 1, (1, 2)),
        (64, 2, 4, 1, (0.5, 1, 2)),
        (64, 2, 8, 1, (1,)),
        (64, 2, 4, 2, (1,)),
    ]:
        for level in levels:
            for fixed in (False, True):
                for root in (True, False):
                    yield n, k, p, refine, level, fixed, root


def trial(job):
    n, k, p, refine, level, fixed, root = job
    return q.evolve(
        n,
        fixed,
        q.amplitude(fixed, level),
        k,
        panels=p,
        refine=refine,
        root=root,
        diagnostics=True,
    )


def follow_up():
    # Diagnose cutoff and timestep sensitivity after the registered runs.
    for fixed in (False, True):
        for level in (1, 2):
            yield 256, 5, 10, 1, level, fixed, False
        for refine in (2, 4, 8):
            yield 64, 5, 10, refine, 1, fixed, True
        for p in (20, 40):
            yield 64, 5, p, 2, 1, fixed, True
        yield 64, 2, 4, 4, 1, fixed, True
        for refine in (4, 8):
            yield 128, 5, 10, refine, 1, fixed, True
        yield 64, 5, 20, 8, 1, fixed, True


def audit(root, trace):
    """First output sample outside the material domain on the independent finer grid."""
    lo, hi, chart = trace[:, 3:].T
    gap = 1 + lo if root else 1 - np.maximum(-lo, hi) / 2
    bad = np.flatnonzero((gap <= 0) | (chart != 0))
    return int(bad[0]) if bad.size else len(trace)


def summary(job, results):
    n, k, p, refine, level, fixed, root = job
    wave, code, event, trace = results[job]
    valid = audit(root, trace)
    paired = results.get((*job[:-1], not root))
    shared = None
    if paired is not None:
        size = min(valid, audit(not root, paired[3]))
        shared = {
            "through": wave[size - 1, 0],
            "minimum": min(wave[:size, 1]),
            "work_over_barrier": wave[size - 1, 13] / q.waist.BARRIER,
        }
    work = wave[-1, 13]
    return {
        "n": n,
        "modes": k,
        "panels": p,
        "refine": refine,
        "sector": "D" if fixed else "N",
        "level": level,
        "force": q.amplitude(fixed, level),
        "law": "root" if root else "canonical",
        "stop": {
            0: "complete",
            -1: "chart",
            -2: "normal",
            -3: "mass",
            -4: "domain",
            -5: "nonfinite",
        }[code],
        "rejected": dict(zip(EVENT, event, strict=True)) if code in (-2, -4) else None,
        "end": wave[-1, 0],
        "audit_first_failure": wave[valid, 0] if valid < len(wave) else None,
        "audit_min_X": min(trace[:, 3]),
        "audit_max_X": max(trace[:, 4]),
        "minimum_before_audit_failure": min(wave[:valid, 1]),
        "shared": shared,
        "work_over_barrier": work / q.waist.BARRIER,
        "relative_balance_error": wave[-1, 14] / work,
        "min_X": trace[-1, 0],
        "max_X": trace[-1, 1],
        "max_normal_speed": wave[-1, 16],
        "max_roughness_after_pulse": max(
            trace[wave[:, 0] >= 8 * np.pi / q.waist.carrier(), 2], default=None
        ),
    }


def weak(fixed):
    checks = []
    for force in (0.04, 0.02, 0.01):
        a, b = [
            q.evolve(32, fixed, force, root=root, end=3, refine=2)[0]
            for root in (False, True)
        ]
        checks.append(
            {
                "force": force,
                "rim_difference": max(abs(a[:, 8] - b[:, 8])),
                "quadrupole_difference": max(abs(a[:, 6] - b[:, 6])),
                "relative_quadrupole_difference": max(abs(a[:, 6] - b[:, 6]))
                / max(abs(a[:, 6])),
            }
        )
    return checks


def save(results):
    OUT.mkdir(exist_ok=True, parents=True)
    report = {
        "registered": [summary(job, results) for job in jobs()],
        "follow_up": [summary(job, results) for job in follow_up()],
        "weak": {"N": weak(False), "D": weak(True)},
    }
    (OUT / "stress.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    for job, (wave, _, _, trace) in results.items():
        n, k, p, refine, level, fixed, root = job
        if n == 128 and k == 5 and p == 10 and level == 1 and refine in (1, 8):
            name = ("D" if fixed else "N") + ("_root" if root else "_canonical")
            data = np.column_stack((wave[:, [0, 1, 13, 14]], trace[:, :5]))
            np.savetxt(
                OUT / f"{name}_{refine}.csv",
                data,
                delimiter=",",
                fmt="%.10g",
                header="t,r_min,work,balance,running_min_X,running_max_X,roughness,audit_min_X,audit_max_X",
            )


def main():
    q.library()
    for fixed in (False, True):
        q.amplitude(fixed, 1)
    grid = [*jobs(), *follow_up()]
    with ThreadPoolExecutor(6) as pool:
        save(dict(zip(grid, pool.map(trial, grid), strict=True)))


if __name__ == "__main__":
    main()
