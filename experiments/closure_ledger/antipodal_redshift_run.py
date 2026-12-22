"""Registered run of docs/antipodal_redshift_prereg.md (freeze efbb5c1)."""
import json
import time
from pathlib import Path

import numpy as np

from .antipodal_redshift import case

FREEZE = "efbb5c1"
OUT = Path(__file__).resolve().parent / "runs/20261130_antipodal_redshift"


def ratio(r, key):
    e, a = r["emit"][key], r["absorb"][key]
    return None if e is None or a is None else a / e


def run():
    started = time.time()
    frozen = json.loads((OUT / "frozen_predictions.json").read_text())
    tol, check = frozen["tolerances"], frozen["numerics"]
    rows = []
    for pred in frozen["rows"]:
        r = case(pred["d"], pred["coupling"], pred["eta_e"], pred["k0"], pred["width"], pred["nmax"])
        r.update(emission=pred["emission"], packet=pred["packet"], prediction=pred)
        if pred["packet"] == "gated":
            r["check_nmax"] = case(pred["d"], pred["coupling"], pred["eta_e"], pred["k0"], pred["width"], check["nmax"])
            r["check_rtol"] = case(pred["d"], pred["coupling"], pred["eta_e"], pred["k0"], pred["width"],
                                   pred["nmax"], rtol=check["rtol"])
        rows.append(r)
    rep = dict(freeze=FREEZE, rows=rows)
    rep.update(gates(rows, tol))
    rep["seconds"] = time.time() - started
    return rep


def gates(rows, tol):
    g = {}
    conf = [r for r in rows if r["coupling"] == "conformal"]
    g1 = [(r["emission"], r["d"], r["packet"], ratio(r, "E_hat") - 1, ratio(r, "E_phys") / r["redshift"] - 1) for r in conf]
    g["G1"] = dict(passed=all(abs(a) <= tol["conformal_identity"] and abs(b) <= tol["conformal_identity"]
                              for *_, a, b in g1), values=g1)
    g2 = [(r["emission"], r["absorb"]["cap_antipode"] - r["emit"]["cap_pole"]) for r in conf
          if r["d"] == 3 and r["packet"] == "gated"]
    g["G2"] = dict(passed=all(abs(x) <= tol["conformal_cap"] for _, x in g2), values=g2)
    mini = [r for r in rows if r["coupling"] == "minimal" and r["packet"] == "gated"]
    g3 = [(r["emission"], r["d"], ratio(r, "J") - 1, ratio(r, "E_ad") / r["prediction"]["wkb_E_ad_ratio"] - 1,
           max(r["emit"]["excluded_fraction"], r["absorb"]["excluded_fraction"])) for r in mini]
    g["G3"] = dict(passed=all(abs(j) <= tol["action"] and abs(w) <= tol["wkb"] and x <= tol["excluded"]
                              for _, _, j, w, x in g3), values=g3)
    gated = [r for r in rows if r["packet"] == "gated"]
    g4 = [(r["emission"], r["d"], r["coupling"], ratio(r, "E_phys"), r["redshift"], ratio(r, "E_phys") / r["redshift"] - 1)
          for r in gated]
    g["G4"] = dict(passed=all(abs(dev) <= tol["branch"] for *_, dev in g4), values=g4)
    worst = 0.0
    for r in gated:
        for key in ("check_nmax", "check_rtol"):
            for q in ("E_hat", "E_phys", "J", "E_ad"):
                base, alt = ratio(r, q), ratio(r[key], q)
                if base is not None and alt is not None:
                    worst = max(worst, abs(alt / base - 1))
    g["N"] = dict(passed=worst <= tol["numerics"], worst=worst)
    if not g["N"]["passed"] or not g["G1"]["passed"] or not g["G2"]["passed"]:
        verdict = "UNRESOLVED_NUMERICALLY"
    elif not g["G3"]["passed"] or not g["G4"]["passed"]:
        verdict = "COUNTEREXAMPLE"
    else:
        verdict = "CONFIRMED"
    return dict(gates=g, verdict=verdict)


def markdown(rep):
    g = rep["gates"]
    L = [f"# Antipodal redshift: registered run against freeze `{rep['freeze']}`", "",
         f"**Verdict: {rep['verdict']}**", "",
         "| η_e | d | coupling | packet | a_e/a_a | E_phys ratio | ÷ redshift | J ratio | E_ad ÷ WKB | cap at antipode | canonical ÷ redshift |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rep["rows"]:
        J = ratio(r, "J")
        ead = ratio(r, "E_ad")
        wkb = r["prediction"]["wkb_E_ad_ratio"]
        L.append(f"| {r['emission']} | {r['d']} | {r['coupling']} | {r['packet']} | {r['redshift']:.6f} | "
                 f"{ratio(r, 'E_phys'):.6f} | {ratio(r, 'E_phys') / r['redshift']:.6f} | "
                 f"{'—' if J is None else f'{J:.6f}'} | "
                 f"{'—' if ead is None else f'{ead / wkb:.6f}'} | "
                 f"{r['absorb']['cap_antipode']:.5f} | {ratio(r, 'E_canonical') / r['redshift']:.4f} |")
    L += ["", "| gate | result |", "|---|---|"]
    L.append(f"| G1 conformal identity | {'pass' if g['G1']['passed'] else 'FAIL'} "
             f"(max {max(max(abs(a), abs(b)) for *_, a, b in g['G1']['values']):.1e}) |")
    L.append(f"| G2 exact antipodal image | {'pass' if g['G2']['passed'] else 'FAIL'} "
             f"(max {max(abs(x) for _, x in g['G2']['values']):.1e}) |")
    L.append(f"| G3 adiabatic action and WKB | {'pass' if g['G3']['passed'] else 'FAIL'} "
             f"(J max {max(abs(j) for _, _, j, _, _ in g['G3']['values']):.1e}, "
             f"WKB max {max(abs(w) for _, _, _, w, _ in g['G3']['values']):.1e}) |")
    L.append(f"| G4 redshift branch within 10% | {'pass' if g['G4']['passed'] else 'FAIL'} "
             f"(max {max(abs(x) for *_, x in g['G4']['values']):.3f}) |")
    L.append(f"| N numerics | {'pass' if g['N']['passed'] else 'FAIL'} (worst {g['N']['worst']:.1e}) |")
    L += ["", f"Run time {rep['seconds']:.0f} s.", ""]
    return "\n".join(L)


def main():
    rep = run()
    (OUT / "probe.json").write_text(json.dumps(rep, indent=1) + "\n")
    (OUT / "probe.md").write_text(markdown(rep))
    print(markdown(rep))


if __name__ == "__main__":
    main()
