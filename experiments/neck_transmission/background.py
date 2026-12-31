"""Cache the optical potential and velocity, retaining valid output only."""
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from experiments.incoming_neck.evolve import Waves
from experiments.incoming_neck.launch import Launch
from experiments.induced_null.incoming import Inward
from geometrodynamics.waves.vortex_energy import change

WEAK = 2.4531196060561406e-8
ENERGY = dict(strong=175, weak=1, matched=150, free=175)
STEPS = {384: 4, 512: 5, 640: 6, 800: 8, 960: 10}
SIGNS = (1, -1)


def prepare(case, sign):
    def make(a):
        if case == "matched":
            return Launch(amplitude=a)
        return Inward(("free" if case == "free" else "pair")+("+" if sign == 1 else "-"), a)
    return make(.004*np.sqrt(ENERGY[case]*WEAK/make(.004).energy))


class Stop(Exception):
    """The constraint check failed beyond the short run."""


class Capture(Waves):
    def observe(self, state, t):
        i = round(t*1000)
        q, v = change(state, -1)
        if i < len(self.optical):
            self.optical[i] = q[0]-q[2], v[0]-v[2]
        if self.full is not None and i <= 1000:
            self.full[i] = state
        if i % 5 == 0:
            checks = super().observe(state, t)[-3:]
            row = [t, q[2].sum(), q[1]@self.equator, *checks]
            if not np.isfinite(row).all():
                raise Stop
            self.trace.append(row)
            if i > 2400 and max(checks) >= 1e-6:
                raise Stop
        return 0.


def key(folder, case, n, sign, damping):
    return Path(folder)/f"{case}_{n}_{sign}_{damping}"


def run(folder, case, n, sign, damping):
    dest = key(folder, case, n, sign, damping)
    dest.parent.mkdir(exist_ok=True, parents=True)
    a = prepare(case, sign)
    m = Capture(a, n, damping=damping)
    m.trace = []
    m.equator = (-1.)**np.arange(n)
    long = case == "strong" or (damping and n <= 512)
    size = 6001 if long else 2401
    m.optical = np.empty((size, 2, n))
    m.full = (np.empty((1001, 2, 8, n)) if case in ("strong", "weak")
              and damping == 0 and n <= 512 else None)
    try:
        m.evolve(sign, np.arange(size)/1000, STEPS[n])
    except Stop:
        if not m.trace or m.trace[-1][0] < 2.4:
            raise
    np.save(dest, m.optical[:round(m.trace[-1][0]*1000)+1])
    if m.full is not None:
        np.save(str(dest)+"_full", m.full)
    row = dict(case=case, n=n, sign=sign, damping=damping, energy=a.energy,
               reserve=a.min_fraction, flux=abs(a.residual), trace=m.trace)
    dest.with_suffix(".json").write_text(json.dumps(row, allow_nan=False))
    print(dest.name, m.trace[-1][0], np.max(np.array(m.trace)[:, 3:]), flush=True)


def jobs():
    for c, ns, d in [("strong", (512, 384), 20), ("strong", (384,), 40),
                     ("strong", (512, 640, 384), 0), ("matched", (512, 384, 640), 20),
                     ("free", (384, 512), 20), ("weak", (384, 512), 0),
                     ("free", (384, 512, 640), 0), ("matched", (384, 512, 640, 800, 960), 0)]:
        for n in ns:
            for s in SIGNS:
                yield c, n, s, d


def generate(folder, workers, batch=None):
    with ProcessPoolExecutor(workers) as pool:
        tasks = [pool.submit(run, folder, *job) for job in (jobs() if batch is None else batch)]
        for f in tasks:
            f.result()
