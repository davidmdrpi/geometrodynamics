"""Registered run of docs/two_time_selection_protocol.md (freeze 4aa166e)."""
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .radiative_split import partition
from .two_time_selection import BARRIER, TIE, energies, least_action, outcome, response
from .two_time_selection_settings import OUT as SETTINGS

FREEZE = "4aa166e"
OUT = SETTINGS.parent
K = 8


def prior_grid(prior, sigma2, nphase, nradial):
    phases = (np.arange(nphase)+.5)*2*np.pi/nphase
    if prior == "ring":
        r = np.full(1, np.sqrt(sigma2))
    else:
        u = (np.arange(nradial)+.5)/nradial
        r = np.sqrt(-sigma2*np.log1p(-u))
    return r[:, None]*np.exp(1j*phases)[None, :]


def metrics(ML, MR, omega, s, sigma2, prior, nphase, nradial, chunk=200):
    """Outcome statistics over the prior grid, evaluated in radial chunks to bound memory."""
    w_all_rows = 1 if prior == "ring" else nradial
    counts = np.zeros(4)
    action_sum, powered_sum, total = 0.0, 0.0, 0
    base_l = energies(ML, omega, s, 0j) > BARRIER*(1+TIE)
    base_r = energies(MR, omega, s, 0j) > BARRIER*(1+TIE)
    full = prior_grid(prior, sigma2, 1, nradial)[:, 0] if prior != "ring" else None
    phases = (np.arange(nphase)+.5)*2*np.pi/nphase
    for start in range(0, w_all_rows, chunk):
        if prior == "ring":
            r = np.full(1, np.sqrt(sigma2))
        else:
            r = abs(full[start:start+chunk])
        w = r[:, None]*np.exp(1j*phases)[None, :]
        o = outcome(energies(ML, omega, s, w), energies(MR, omega, s, w))
        counts += [np.count_nonzero(o == k) for k in range(4)]
        single = (o == 1) | (o == 2)
        powered = ((o == 1) & ~base_l) | ((o == 2) & ~base_r)
        action_sum += float(np.sum(abs(w[single])**2))
        powered_sum += float(np.count_nonzero(powered & single))
        total += o.size
    probs = counts/total
    acc = probs[1]+probs[2]
    nsingle = counts[1]+counts[2]
    return dict(p_none=float(probs[0]), p_left=float(probs[1]), p_right=float(probs[2]), p_both=float(probs[3]),
                acceptance=float(acc), p_left_given_single=(float(probs[1]/acc) if acc > 0 else None),
                admitted_hidden_action=(action_sum/nsingle if nsingle else None),
                hidden_powered_fraction=(powered_sum/nsingle if nsingle else None))


def cell(task):
    st, pair, boundary, angle, z, J = task
    g = st["grid"]
    R = response(tuple(pair), angle, boundary, st["duration"])
    ML, MR = R["left"], R["right"]
    omega, s = K/(1+z), np.sqrt(J)
    born = next(b["p_born"] for b in st["born"] if b["pair"] == list(pair) and b["boundary"] == boundary
                and abs(b["angle_over_pi"]-angle) < 1e-12)
    P = partition(tuple(pair), angle, boundary, st["duration"])
    validation = max(max(abs(R[k][0, 0].real-P[k]) for k in P), float(abs(sum(R.values())-np.eye(2)).max()))
    selections = []
    for prior in st["priors"]:
        for sigma2 in st["sigma2"]:
            m = metrics(ML, MR, omega, s, sigma2, prior, g["nphase"], g["nradial"])
            c = metrics(ML, MR, omega, s, sigma2, prior, g["check_nphase"], g["check_nradial"])
            m["numerics"] = max(abs(m[k]-c[k]) for k in ("p_none", "p_left", "p_right", "p_both"))
            m.update(prior=prior, sigma2=sigma2)
            selections.append(m)
    rmax = g["least_rmax_factor"]*np.sqrt(J)
    la = least_action(ML, MR, omega, s, rmax, g["least_nr"], g["least_nphase"])
    lc = least_action(ML, MR, omega, s, rmax, g["check_least_nr"], g["check_least_nphase"])

    def choose(d):
        l, r = d["left"], d["right"]
        if l is None and r is None:
            return None
        if r is None or (l is not None and l < r):
            return "left"
        if l is None or r < l:
            return "right"
        return "tie"
    least = dict(left=la["left"], right=la["right"], selected=choose(la), check_selected=choose(lc),
                 check_change=max((abs(a-b)/max(b, 1e-12) for a, b in ((la["left"], lc["left"]), (la["right"], lc["right"]))
                                   if a is not None and b is not None and max(a, b) > 1e-3), default=0.0))
    return dict(pair=list(pair), boundary=boundary, angle_over_pi=angle, z=z, J=J, p_born=born,
                source_left_energy=float(energies(ML, omega, s, 0j)), source_right_energy=float(energies(MR, omega, s, 0j)),
                validation=validation, selections=selections, least_action=least)


def gates(cells, st):
    tol = st["tolerances"]
    g = {}
    g["V"] = dict(passed=max(c["validation"] for c in cells) <= tol["validation"], worst=max(c["validation"] for c in cells))
    num = max(s["numerics"] for c in cells for s in c["selections"])
    least_ok = all(c["least_action"]["selected"] == c["least_action"]["check_selected"] for c in cells)
    least_change = max(c["least_action"]["check_change"] for c in cells)
    g["N"] = dict(passed=num <= tol["numerics_probability"] and least_ok and least_change <= tol["numerics_least_action"],
                  worst_probability=num, least_selection_stable=least_ok, worst_least_change=least_change)
    per = {}
    for prior in st["priors"]:
        for sigma2 in st["sigma2"]:
            dev, used, worst_cell = 0.0, 0, None
            for c in cells:
                s = next(x for x in c["selections"] if x["prior"] == prior and x["sigma2"] == sigma2)
                if s["acceptance"] >= tol["min_acceptance"]:
                    used += 1
                    d = abs(s["p_left_given_single"]-c["p_born"])
                    if d > dev:
                        dev, worst_cell = d, (c["pair"], c["boundary"], c["angle_over_pi"], c["z"], c["J"])
            per[f"{prior}:{sigma2}"] = dict(max_deviation=dev, cells_used=used, worst_cell=worst_cell,
                                            passed=used > 0 and dev <= tol["born"])
    g["H"] = dict(passed=any(v["passed"] for v in per.values()), per_prior=per)
    d_cells = [c for c in cells if abs(c["p_born"]-.5) > 1e-9]
    wrong = [(c["pair"], c["boundary"], c["angle_over_pi"], c["z"], c["J"], c["least_action"]["selected"])
             for c in d_cells if c["least_action"]["selected"] != ("left" if c["p_born"] > .5 else "right")]
    g["D"] = dict(passed=not wrong, cells=len(d_cells), mismatches=wrong)
    if not g["V"]["passed"] or not g["N"]["passed"]:
        verdict = "UNRESOLVED_NUMERICALLY"
    elif g["H"]["passed"]:
        verdict = "CONFIRMED"
    else:
        verdict = "COUNTEREXAMPLE"
    return dict(gates=g, verdict=verdict)


def run(workers=4):
    started = time.time()
    st = json.loads(SETTINGS.read_text())
    tasks = [(st, pair, boundary, angle, z, J) for pair, boundary in st["configs"] for angle in st["angles_over_pi"]
             for z in st["redshifts"] for J in st["actions"]]
    with ProcessPoolExecutor(workers) as pool:
        cells = list(pool.map(cell, tasks))
    rep = dict(freeze=FREEZE, cells=cells)
    rep.update(gates(cells, st))
    rep["seconds"] = time.time()-started
    return rep


def markdown(rep):
    g = rep["gates"]
    L = [f"# Two-time single-record selection on #382's splitter: registered run against `{rep['freeze']}`", "",
         f"**Verdict: {rep['verdict']}**", "",
         f"* V validation: {'pass' if g['V']['passed'] else 'FAIL'} (worst {g['V']['worst']:.1e})",
         f"* N numerics: {'pass' if g['N']['passed'] else 'FAIL'} (probability {g['N']['worst_probability']:.1e}, "
         f"least-action selection stable {g['N']['least_selection_stable']}, minimal-action change {g['N']['worst_least_change']:.1e})",
         f"* H Born from measure-weighted selection: {'pass' if g['H']['passed'] else 'FAIL'}",
         f"* D least action selects the larger-weight arm: {'pass' if g['D']['passed'] else 'FAIL'} "
         f"({len(g['D']['mismatches'])} mismatches in {g['D']['cells']} cells)", "",
         "| prior | σ² | cells with P_acc ≥ 0.05 | max \\|P(L|single) − p_Born\\| | worst cell | pass |", "|---|---|---|---|---|---|"]
    for key, v in g["H"]["per_prior"].items():
        prior, sigma2 = key.split(":")
        L.append(f"| {prior} | {sigma2} | {v['cells_used']} | {v['max_deviation']:.4f} | {v['worst_cell']} | {'yes' if v['passed'] else 'no'} |")
    L += ["", f"Run time {rep['seconds']:.0f} s.", ""]
    return "\n".join(L)


def plain(x):
    """JSON fallback for numpy scalars (the first run failed here, before writing any output)."""
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x))


def main():
    rep = run()
    (OUT/"probe.json").write_text(json.dumps(rep, indent=1, default=plain)+"\n")
    (OUT/"probe.md").write_text(markdown(rep))
    print(markdown(rep))


if __name__ == "__main__":
    main()
