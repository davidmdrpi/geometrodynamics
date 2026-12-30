"""Static first-pass scale proposed in the review of #456."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from experiments.flux_activation.branch import Branch, measure
from .exchange import CASES, K, prepare, static


def estimate(case, modes, tip, tol):
    flux, part, _ = case
    seed = static.Space(.1, flux, .8, 3., tip=tip)
    ref = static.Space(.1, flux, part, 3., seed, tip=tip, tol=tol)
    target = measure(ref)["period"]

    def error(b):
        return measure(Branch(ref, b, ref, tol))["period"]-target

    bracket = (.098, .0995) if flux == .70 else (.097, .098)
    b = brentq(error, *bracket, xtol=1.e-13)
    near = Branch(ref, b, ref, tol)
    m = measure(near)
    inertia = -2*m["P"]/m["slope"]
    gap = near.wound-ref.wound
    omega = np.mean(modes.tone[:2])
    scale = near.lapse*gap*inertia/(2*K*modes.circle*omega*ref.b**3)
    circle = near.fields(np.array([near.end]))['W'][0]
    return dict(flux=flux, part=part, tip=tip, tol=tol, target=target, neighbor=m,
                lapse=near.lapse, delta=gap, I=inertia, W_E=modes.circle, omega=omega,
                log_circle=np.log(circle/modes.circle), action_over_b3=scale)


def run():
    rows = []
    for case in CASES:
        _, modes = prepare(case)
        for tip, tol in ((3e-5, 3e-8), (1.5e-5, 3e-9)):
            rows.append(estimate(case, modes, tip, tol))
    return rows


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
