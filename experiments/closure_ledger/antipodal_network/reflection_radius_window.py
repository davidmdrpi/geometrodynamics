"""Post-scan dimensionless threshold crossings for the sampled Ellis barrier."""
import json

import numpy as np
from scipy.optimize import brentq

from . import reflection_deadline as probe


def run():
    def transmission(k):
        return abs(probe.ground.barrier.scattering([k])[1][0])**2
    lower = brentq(lambda k:transmission(k)-.05,.1,.5)
    upper = brentq(lambda k:transmission(k)-.90,.6,2.)
    grid = np.linspace(.01,4.,400)
    _, t = probe.ground.barrier.scattering(grid)
    if np.min(np.diff(abs(t)**2)) < -1e-6:
        raise ValueError("Recheck monotonicity on the frequency interval")
    rows={}
    for case in ("short","primary","long"):
        _, f=probe.filter_values(case,80)
        line=probe.geometry(case)["lines"]["native"]
        rows[case]=dict(min_b=upper/(.95*line),max_b=lower/f["upper_wing"])
    return dict(k_at_T05=lower,k_at_T90=upper, width80_edge_windows=rows)


if __name__=="__main__":
    probe.OUT.mkdir(parents=True,exist_ok=True)
    (probe.OUT/"radius_window.json").write_text(json.dumps(run(),indent=2)+"\n")
