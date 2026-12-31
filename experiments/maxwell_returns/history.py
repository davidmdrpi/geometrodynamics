"""Extend the filtered #464 histories, retaining the last valid prefix."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.integrate import DOP853

from experiments.delayed_maxwell import background as bg
from experiments.neck_transmission.background import Stop

END = 26134


class History(bg.Capture):
    def observe(self, state, t):
        super().observe(state, t)
        i = round(t*1000)
        if i % 1000 == 0:
            print(self.label, self.n, i, self.trace[-1][1:], flush=True)
        if i % 5 == 0 and max(self.trace[-1][3:]) >= 1e-6:
            raise Stop
        self.last = i
        return 0.


def high_order(m, sign):
    """Fixed-step eighth-order refinement on the same output mesh."""
    state = m.initial(sign)
    stages = np.empty((DOP853.n_stages, state.size))
    weights = .001*np.vstack((DOP853.A[1:], DOP853.B))
    m.observe(state, 0.)
    for i in range(1, END+1):
        y = state
        for j, w in enumerate(weights):
            stages[j] = m.rhs(y).ravel()
            y = state+(w[:j+1]@stages[:j+1]).reshape(state.shape)
        state = y
        m.observe(state, i/1000)


def generate(root, case, n, refine=False):
    x, s = bg.CASES[case]
    a = bg.prepare(x)
    m = History(a, n, damping=20)
    m.label, m.last = case, -1
    m.trace, m.full, m.equator = [], None, (-1.)**np.arange(n)
    m.optical = np.empty((END+1, 2, n))
    equal = bg.equal_stress(m)
    try:
        if refine:
            high_order(m, s)
        else:
            m.evolve(s, np.arange(END+1)/1000, bg.STEPS[n])
    except Stop:
        pass
    row = dict(case=case, n=n, sign=s, X=x, equal=equal, energy=a.energy,
               reserve=a.min_fraction, flux=abs(a.residual), trace=m.trace, last=m.last, refine=refine)
    path = root/f"{case}_{n}"
    np.save(path, m.optical[:m.last+1])
    path.with_suffix(".json").write_text(json.dumps(row, allow_nan=False))
    print("finished", case, n, m.last, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    args.root.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [pool.submit(generate, args.root, name, n, args.refine)
                for name in (("plus", "minus") if args.refine else bg.CASES)
                for n in bg.GRIDS]
        for job in jobs:
            job.result()
