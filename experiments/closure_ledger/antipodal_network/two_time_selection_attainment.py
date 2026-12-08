"""Post hoc, after the #384 verdict: is #384's least action attained in each cell?

#385 proves in Lean that at the decoupled zero-angle endpoint the admitted actions form
the open ray (B/g, inf), so no least-action history exists. This module classifies every
registered cell. For each arm a, it minimizes |w|^2 over the closure of the admitted set,
E_a >= B and E_other <= B. The infimum is attained exactly when the firing constraint is
slack at the optimum (E_a > B). If E_a = B binds, the boundary history is silent under
the strict pointer rule, so no admitted history attains the infimum.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from .two_time_selection import BARRIER, TIE, energies, response

RUN = Path(__file__).resolve().parents[1] / 'runs/20261201_two_time_selection'
B = BARRIER*(1+TIE)


def infimum(Ma, Mb, omega, s, starts=24):
    best = None
    for th in np.linspace(0, 2*np.pi, starts, endpoint=False):
        for r0 in (0.05, 0.3, 1.0, 2.0):
            cons = [{'type': 'ineq', 'fun': lambda x: energies(Ma, omega, s, x[0]+1j*x[1])-B},
                    {'type': 'ineq', 'fun': lambda x: B-energies(Mb, omega, s, x[0]+1j*x[1])}]
            res = minimize(lambda x: x[0]**2+x[1]**2, [r0*np.cos(th), r0*np.sin(th)], method='SLSQP',
                           constraints=cons, options=dict(ftol=1e-14, maxiter=500))
            w = complex(*res.x)
            if res.success and energies(Ma, omega, s, w) >= B-1e-9 and energies(Mb, omega, s, w) <= B+1e-9:
                if best is None or res.fun < best[0]-1e-12:
                    best = (res.fun, w)
    if best is None:
        return None
    ea, eb = energies(Ma, omega, s, best[1]), energies(Mb, omega, s, best[1])
    return dict(infimum=float(best[0]), firing_slack=float(ea-B), silent_slack=float(B-eb),
                attained=bool(ea-B > 1e-7))


def classify():
    rep = json.loads((RUN/'probe.json').read_text())
    rows = []
    for c in rep['cells']:
        omega, s = 8/(1+c['z']), np.sqrt(c['J'])
        n = int(c['source_left_energy'] > B)+int(c['source_right_energy'] > B)
        source = ('none', 'single', 'double')[n]
        row = dict(pair=c['pair'], boundary=c['boundary'], angle_over_pi=c['angle_over_pi'], z=c['z'], J=c['J'],
                   p_born=c['p_born'], source_outcome=source, grid_left=c['least_action']['left'],
                   grid_right=c['least_action']['right'], grid_selected=c['least_action']['selected'])
        if source == 'single':
            row.update(least_action_exists=True, infimum=0.0, left=None, right=None)
        else:
            R = response(tuple(c['pair']), c['angle_over_pi'], c['boundary'], 2048)
            L, Rr = infimum(R['left'], R['right'], omega, s), infimum(R['right'], R['left'], omega, s)
            cand = [(v['infimum'], name, v) for name, v in (('left', L), ('right', Rr)) if v is not None]
            low = min(cand)[0] if cand else None
            tied = [x for x in cand if abs(x[0]-low) <= 1e-9*max(1, low)] if cand else []
            row.update(left=L, right=Rr, infimum=low,
                       infimum_arm=(tied[0][1] if len(tied) == 1 else 'tie') if cand else None,
                       least_action_exists=bool(cand) and all(x[2]['attained'] for x in tied))
        rows.append(row)
    summary = {}
    for r in rows:
        key = f"{r['source_outcome']}: {'attained' if r['least_action_exists'] else 'not attained'}"
        summary[key] = summary.get(key, 0)+1
    upper = all((r['grid_left'] is None or r['left'] is None or r['grid_left'] >= r['left']['infimum']-1e-9) and
                (r['grid_right'] is None or r['right'] is None or r['grid_right'] >= r['right']['infimum']-1e-9)
                for r in rows)
    ranking = [r for r in rows if r['source_outcome'] != 'single' and r.get('infimum_arm') not in (None, 'tie')]
    agree = sum(r['grid_selected'] == r['infimum_arm'] for r in ranking)
    d_cells = {(tuple(m[0]), m[1], round(m[2], 10), m[3], m[4]) for m in rep['gates']['D']['mismatches']}
    d_split = {}
    for r in rows:
        if (tuple(r['pair']), r['boundary'], round(r['angle_over_pi'], 10), r['z'], r['J']) in d_cells:
            k = 'least action not attained' if not r['least_action_exists'] else 'least action attained'
            d_split[k] = d_split.get(k, 0)+1
    return dict(note='post hoc, after the registered verdict; does not change it', classes=summary,
                grid_values_are_upper_bounds=upper, untied_cells=len(ranking), grid_selection_matches_infimum=agree,
                d_mismatches_by_attainment=d_split, rows=rows)


if __name__ == '__main__':
    out = classify()
    (RUN/'attainment.json').write_text(json.dumps(out, indent=1, default=float)+'\n')
    print(json.dumps({k: v for k, v in out.items() if k != 'rows'}, indent=1))
