"""Frozen settings and Born weights for docs/two_time_selection_protocol.md.

The Born weight of each cell is the left share of absorbed work with no hidden input,
p = E_L/(E_L + E_R) at w = 0, which is #382's published partition. For equal arms it is
cos^2 chi. Nothing in this file evaluates a selection.
"""
import json
from pathlib import Path

import numpy as np

from .two_time_selection import response

OUT = Path(__file__).resolve().parents[1] / 'runs/20261201_two_time_selection/frozen_settings.json'

CONFIGS = [((36, 36), 'antipodal'), ((12, 12), 'open'), ((4, 4), 'identity'), ((4, 36), 'antipodal')]
ANGLES = [0, 1/12, 1/6, 1/4, 1/3, 5/12, 1/2]          # chi / pi
DURATION = 2048
REDSHIFTS = [0, 3]
ACTIONS = [1, 2, 4]
PRIORS = ['gaussian', 'ring']
SIGMA2 = [0.05, 0.1, 0.25, 0.5, 1, 2, 4]
GRID = dict(nphase=8192, nradial=2000, check_nphase=16384, check_nradial=4000,
            least_rmax_factor=3.0, least_nr=3000, least_nphase=2048,
            check_least_nr=6000, check_least_nphase=4096)
TOL = dict(born=0.02, min_acceptance=0.05, validation=1e-12, numerics_probability=2e-3,
           numerics_least_action=0.01)


def settings():
    born = []
    for pair, boundary in CONFIGS:
        for angle in ANGLES:
            R = response(pair, angle, boundary, DURATION)
            el, er = R['left'][0, 0].real, R['right'][0, 0].real
            born.append(dict(pair=list(pair), boundary=boundary, angle_over_pi=angle,
                             left_share=el, right_share=er, p_born=el/(el+er)))
    return dict(configs=[[list(p), b] for p, b in CONFIGS], angles_over_pi=ANGLES, duration=DURATION,
                redshifts=REDSHIFTS, actions=ACTIONS, priors=PRIORS, sigma2=SIGMA2, grid=GRID,
                tolerances=TOL, barrier=2.0, born=born)


if __name__ == '__main__':
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(settings(), indent=1) + '\n')
    print(OUT)
