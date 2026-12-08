"""Replay the registered warm/cold standing preparation, old stencil audit and controls."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .characteristic_mass import run
from .inner_horizon_coupled import coupled
from .subgap_neck import exact_clock, reference

OUT = Path(__file__).resolve().parents[1]/'runs/20261128_characteristic_mass/probe.json'


def experiment(case):
    gap, cells, stretch, epsilon = case
    warm = gap == .05
    ref = reference(gap)
    targets = ([.75, 1.2, 1.3, 1.38, 1.4, 1.43, 1.445] if warm else
               [.5*ref['turn_tau'], .6*ref['turn_tau'], 1.0693, 1.09, 1.11, 1.12, 1.13])
    duration = (150 if warm else 265) if epsilon else (200 if warm else 900)
    result = run(gap, epsilon, cells, stretch, duration, 15, targets)
    # The vacuum controls continue analytically through their own inner bifurcation.
    if not epsilon:
        times = [s['tau'] for s in result['samples']]
        orbit = exact_clock(ref, times)
        result['vacuum_max_radius_error'] = max(abs(z[0]-s['r']) for z,s in zip(orbit,result['samples']))
        result['vacuum_max_velocity_error'] = max(abs(z[1]-s['U']) for z,s in zip(orbit,result['samples']))
        times = [ref['turn_tau']+d for d in (-.005, 0., .005)]
        result['vacuum_extension'] = list(zip(times,exact_clock(ref,times)))
    return result


def audit(step):
    result = coupled(step, .005, end_fraction=.75, audit_rejections=True)
    return {key:result[key] for key in ('step','end','stop','rejections')}


CASES = [(gap, n, stretch, .005) for gap in (.05,.01)
         for n,stretch in ((768,7.),(1536,7.),(3072,7.),(1536,6.))]
CASES += [(gap,192,5.,0.) for gap in (.05,.01)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        cases = list(pool.map(experiment, CASES))
        old = list(pool.map(audit, (.006,.003,.0015)))
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(dict(cases=cases,stencil_audit=old),indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
