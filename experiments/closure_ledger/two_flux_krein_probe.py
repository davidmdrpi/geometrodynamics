"""Reproduce the signed-energy test. Use OPENBLAS_NUM_THREADS=1. See docs/two_flux_krein_protocol.md."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from geometrodynamics.bulk import closed_shapes as cs
from geometrodynamics.bulk import two_flux_krein as kr
from geometrodynamics.bulk import two_flux_space as tf
from experiments.closure_ledger.second_flux_probe import allowed

GRIDS = ((36, 1), (46, 3))
RADII = (0.082, 0.16, 0.1)


def measure(space, n, g, resonance):
    data = kr.radial_data(space, n, g)
    mass, omega = data["mass"], data["omega"]
    diag = np.diag(mass)
    sliced = kr.reslice(data)
    defect, mixed = kr.nonlinear(data)
    result = dict(points=n, gauge=g, omega=omega.tolist(), mass=diag.tolist(),
                  cross=float(abs(mass[0, 1])/np.sqrt(abs(diag.prod()))),
                  root_leakage=float(max(abs(data["roots"].imag/data["roots"].real))),
                  profile_leakage=data["leakage"], quadratic_defect=defect.tolist(),
                  slicing_shift=float(abs(sliced["mass"]-mass).max()/min(abs(diag))))
    if resonance:
        result.update(cubic=float(mixed.real), cubic_imag=float(mixed.imag),
                      cubic_resliced=float(kr.nonlinear(sliced)[1].real),
                      cubic_double_radius=float(kr.nonlinear(data, 0.08)[1].real))
        if diag.prod() < 0 and abs(omega[1]/omega[0]-2) < 0.02:
            g1, g2 = kr.resonant_rates(mass, omega, mixed.real)
            result.update(g1=float(g1), g2=float(g2), growth_coefficient=float(np.sqrt(g1*g2)))
            if g1*g2 > 0:
                result["envelope"] = kr.envelope_control(g1, g2)
    return result


def classify(checks, runs, edges=None):
    """Apply registered tests separately from the cubic diagnostic."""
    a, b = runs
    good = all(np.isfinite(v) and abs(v) < 1e-8 for v in checks.values())
    for run in runs:
        good &= run["cross"] < 0.02 and run["root_leakage"] < 0.01
        good &= 0 < run["omega"][0] < run["omega"][1]
    for key in ("omega", "mass"):
        good &= all(abs(x-y) < 0.02*abs(y) for x, y in zip(a[key], b[key]))
    opposite = all(np.prod(run["mass"]) < 0 for run in runs)
    if edges:
        lo, hi = edges
        width = hi["right"] - hi["left"]
        good &= all(abs(lo[key]-hi[key]) < 0.05*width for key in ("left", "right"))
        good &= all(abs(r["omega"][1]/r["omega"][0]-2) < 0.02 for r in runs)
        for e in edges:
            opposite &= (e["left"] < e["resonance"] < e["right"] and e["trace"] < 0
                         and all(abs(im) > 0.01*abs(re) for re, im in e["below"])
                         and any(re > 0 and abs(im) < 0.01*re for re, im in e["above"]))
    return "unresolved" if not good else ("opposite" if opposite else "failed")


def case(b, Q, edges=None):
    p = tf.static_space(b, Q)
    checks = tf.checks(p)
    runs = [measure(p, n, g, edges is not None) for n, g in GRIDS]
    return dict(b=b, Q=Q, checks=checks, grids=runs, edges=edges, result=classify(checks, runs, edges))


def angular_rows(Q):
    """All sectors allowed by either rule plus two parity-excluded controls."""
    p = tf.static_space(0.1, Q)
    for n, g in GRIDS:
        for k in range(9):
            for m in range(5):
                for sign in (1, -1):
                    if not (any(allowed(k, m, sign, h) for h in (False, True)) or (k <= 1 and m == 0)):
                        continue
                    a = cs.growing(p, k, m, sign, points=n, gauge=g, least=0.001)
                    yield [n, k, m, sign, a["false"], a["unmatched"],
                           [[j, v.real, v.imag] for j, v in a["shapes"]]]


def angular_summary(rows):
    out = {}
    for turn in (False, True):
        kept = [r for r in rows if allowed(*r[1:4], turn)]
        expected = {(n, k, m, (-1)**(k+m*turn)) for n, _ in GRIDS for k in range(9) for m in range(5)}
        if len(kept) != len(expected) or {tuple(r[:4]) for r in kept} != expected:
            raise ValueError("incomplete scan")
        out[str(turn)] = dict(sectors_times_grids=len(kept), removed=sum(r[4] for r in kept),
                              unmatched=sum(r[5] for r in kept), growth=[r for r in kept if r[6]])
    out["excluded_controls"] = [r for r in rows if r[2] == 0 and not allowed(*r[1:4], False)]
    return out


def toward_collision(edges):
    """Exploratory points approaching the left edge from the oscillatory side."""
    rows = []
    for fraction in (0.25, 0.0625, 0.015625, 0.00390625):
        Q = edges["left"] + fraction*(edges["right"]-edges["left"])
        p = tf.static_space(0.1, Q)
        data = [kr.radial_data(p, n, g) for n, g in GRIDS]
        rows.append(dict(Q=Q, fraction=fraction, mass=[np.diag(d["mass"]).tolist() for d in data],
                         omega=[d["omega"].tolist() for d in data]))
    return rows


def report(windows, scan=None):
    reference = case(0.1, 0.54550)
    resonances = [case(b, edges[1]["resonance"], edges) for b, edges in zip(RADII, windows, strict=True)]
    cases = [reference, *resonances[:2]]
    status = [r["result"] for r in cases]
    if any(np.sign(r["grids"][1]["mass"][0]) != np.sign(reference["grids"][1]["mass"][0]) for r in cases):
        status.append("failed")
    verdict = ("UNRESOLVED" if "unresolved" in status else
               "PREDICTION_FAILED" if "failed" in status else "OPPOSITE_SLOW_MODE_ENERGIES")
    return dict(verdict_class=verdict, reference=reference, resonances=resonances,
                toward_collision=toward_collision(windows[-1][1]),
                angular_at_b_0_1_resonance=angular_summary(scan) if scan is not None else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angular", action="store_true", help="include exploratory angular scan")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    windows = [[kr.window(b, n, g) for n, g in GRIDS] for b in RADII]
    rows = list(angular_rows(windows[-1][1]["resonance"])) if args.angular else None
    result = report(windows, rows)
    if args.out:
        args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(result["verdict_class"] if args.out else json.dumps(result, indent=2, allow_nan=False))
