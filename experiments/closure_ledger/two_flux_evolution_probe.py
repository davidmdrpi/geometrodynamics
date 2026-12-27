"""Nonlinear evolution registered in docs/two_flux_evolution_protocol.md. Set OPENBLAS_NUM_THREADS=1."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from geometrodynamics.bulk import two_flux_space as tf
from geometrodynamics.bulk.two_flux_evolution import DETUNED, G, RESONANCE, Radial, evolve

GRIDS = ((44, 4), (52, 4), (52, 2))
CASES = ((RESONANCE, 1e-6), (RESONANCE, 5e-7), (DETUNED, 1e-6))
COLUMNS = ["time", "slow_gain", "fast_gain", "delta_log_W_eq", "delta_log_R_eq",
           "total_over_initial_kinetic", "pair_quadratic_over_initial_kinetic"]


def circle_check(row):
    """Read both frequencies from W alone with independent, slowly varying sine and cosine coefficients."""
    data = np.array(row["trace"])
    t, w = data[:, 0], data[:, 3]
    a, b = row["omega"]
    waves = np.array([np.cos(t*a), np.cos(t*b), np.sin(t*a), np.sin(t*b), np.ones_like(t)]).T
    basis = np.polynomial.legendre.legvander(2*t/t[-1]-1, 3)
    design = (waves[:, :, None]*basis[:, None, :]).reshape(len(t), -1)
    coef = np.linalg.lstsq(design, w, rcond=None)[0]
    ends = coef.reshape(5, -1)@basis[[0, -1]].T
    amp = np.hypot(ends[:2], ends[2:4])
    return dict(gain=(amp[:, 1]/amp[:, 0]).tolist(), relative_error=np.linalg.norm(w-design@coef)/np.linalg.norm(w))


def doubling(row):
    """First crossing of gain two by each projected amplitude, interpolated between samples."""
    times = []
    data = np.array(row["trace"])
    for j in (1, 2):
        crossing = np.flatnonzero(data[:, j] >= 2)
        if not len(crossing):
            times.append(None)
            continue
        i = crossing[0]
        times.append(float(np.interp(2, data[i-1:i+1, j], data[i-1:i+1, 0])))
    return times


def judge(rows, static):
    runs = {(r["Q"], r["A"], r["sign"], r["n"], r["max_dt"]): r for r in rows}
    expected = {(q, a, s, n, h) for q, a in CASES for s in (1, -1) for n, h in GRIDS}
    if len(rows) != len(expected) or set(runs) != expected:
        raise ValueError("expected every registered grid, amplitude, phase and control exactly once")
    clean = set(static) == {str(RESONANCE), str(DETUNED)} and all(
        abs(x[key]) < 1e-8 for x in static.values() for key in ("equation", "relation"))
    stable, resonant, control = True, True, True
    changes = []
    for q, a in CASES:
        for sign in (1, -1):
            gains = []
            for grid in GRIDS:
                r = runs[(q, a, sign) + grid]
                clean &= (all(r["maxima"][k] < 1e-8 for k in ("hamiltonian", "momentum", "axis", "axis_rate"))
                          and r["initial_check"]["energy"] < 0.01 and r["energy_scale"] > 0
                          and abs(2*G*a*r["duration"]-1) < 1e-10 and np.isfinite(r["gain"]).all())
                gains.append(r["gain"][0])
            if q == RESONANCE:
                changes.append(max(abs(v/gains[-1]-1) for v in gains) if gains[-1] > 0 else float("inf"))
                stable &= all(sign*(v-1) > 0 for v in gains)
                resonant &= all(abs(v/(2 if sign == 1 else 2/3)-1) <= 0.2 for v in gains)
            else:
                control &= all(abs(v-1) <= 0.1 for v in gains)
    stable &= max(changes) < 0.05
    verdict = ("UNRESOLVED" if not (clean and stable) else
               "PHASE_DEPENDENT_GROWTH_IN_RADIAL_EQUATIONS" if resonant and control else "PREDICTION_FAILED")
    return dict(verdict_class=verdict, constraints=bool(clean), refinement=bool(stable),
                max_gain_change=max(changes), resonant_prediction=bool(resonant), detuned_prediction=bool(control))


def run(extended=False):
    for q in (RESONANCE, DETUNED):
        p = tf.static_space(0.1, q)
        for n, h in GRIDS:
            m = Radial(p, n)
            for Q, a in CASES:
                if q == Q:
                    for sign in (1, -1):
                        yield dict(evolve(m, a, sign, h), Q=q)
    if extended:
        q = RESONANCE
        m = Radial(tf.static_space(0.1, q), 52)
        for a in (1e-6, 5e-7):
            for h in (2, 1):
                yield dict(evolve(m, a, 1, h, end=1.25/(2*G*a), samples=320), Q=q, extension=True)


def report(results):
    static = {str(q): tf.checks(tf.static_space(0.1, q)) for q in (RESONANCE, DETUNED)}
    registered = [r for r in results if not r.get("extension")]
    checks = judge(registered, static)
    summaries = []
    for r in results:
        s = {k: v for k, v in r.items() if k != "trace"}
        s["circle_fit"] = circle_check(r)
        if r.get("extension"):
            s["doubling_times"] = doubling(r)
        summaries.append(s)
    return dict(**checks, static=static, columns=COLUMNS, runs=summaries)


def save(path, results):
    path.mkdir(exist_ok=True, parents=True)
    summary = report(results)
    (path/"probe.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    model = Radial(tf.static_space(0.1, RESONANCE), 52)
    for a, name in ((1e-6, "full"), (5e-7, "half")):
        y, v = model.initial(a, 1)
        np.savetxt(path/f"initial_{name}.csv", np.column_stack([model.ell, y.T, v.T]),
                   fmt="%.17g", delimiter=",", comments="", header="ell,s,w,r,c,z,st,wt,rt,ct,zt")
    for i, row in enumerate(results):
        np.savetxt(path/f"run_{i:02d}.csv", row["trace"], fmt="%.10g", delimiter=",",
                   header=",".join(COLUMNS), comments="")
    return summary["verdict_class"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="include exploratory doubling-time check")
    parser.add_argument("--out", type=Path, help="folder for the archive. Without it the report is printed")
    args = parser.parse_args()
    results = list(run(args.extended))
    print(save(args.out, results) if args.out else json.dumps(report(results), indent=2, allow_nan=False))
