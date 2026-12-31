"""Generate the monitored histories for the registered comparison."""
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from experiments.incoming_neck.launch import Launch
from experiments.neck_transmission.background import prepare, SIGNS, WEAK, Stop

from .grid import Grid, Eighth

STEPS = {1280: 1, 1536: 2}
ORIGINAL = {1536: 4, 2048: 5, 2560: 6, 3072: 8}


def launch(case, sign):
    if case == "off":
        a = Launch(coupled=False)
        return Launch(.004*np.sqrt(150*WEAK/a.energy), coupled=False)
    return prepare(case, sign)


class Recorder:
    def observe(self, state, t):
        i = round(1000*t)
        a = self.modes(state)
        self.optical[i] = a[:, 0]-a[:, 2]
        if i % 5 == 0:
            row = [t, *self.diagnostics(a)]
            if not np.isfinite(row).all():
                raise ArithmeticError("nonfinite background")
            self.trace.append(row)
            if max(row[3:]) >= 1e-6:
                raise Stop
        return 0.


class History(Recorder, Eighth):
    pass


class Original(Recorder, Grid):
    pass


def run(folder, case, n, sign, original=False, rate=40):
    dest = Path(folder)/f"{case}_{n}_{sign}"
    dest.parent.mkdir(parents=True, exist_ok=True)
    a = launch(case, sign)
    model = Original(a, n) if original else History(a, n, radius=16, rate=rate)
    matched = None
    if case in ("matched", "off"):
        p, m = model.initial(1), model.initial(-1)
        matched = bool(np.array_equal(p[0], m[0]) and not p[0, 7].any()
                       and np.array_equal(p[1, :7], m[1, :7])
                       and np.array_equal(p[1, 7], -m[1, 7]) and p[1, 7].any()
                       and np.array_equal(model.rhs(p)[1, :6], model.rhs(m)[1, :6]))
    model.trace = []
    model.optical = np.empty((6001, 2, n))
    try:
        if original:
            model.evolve(sign, np.arange(6001)/1000, ORIGINAL[n])
        else:
            model.integrate(sign, 6001, STEPS[n])
    except Stop:
        pass
    end = model.trace[-1][0]
    row = dict(case=case, n=n, sign=sign, rate=0 if original else rate, original=original,
               matched=matched, energy=a.energy,
               reserve=a.min_fraction, flux=abs(a.residual), trace=model.trace)
    np.save(dest, model.optical[:round(end*1000)+1])
    dest.with_suffix(".json").write_text(json.dumps(row, allow_nan=False))
    print(dest.name, end, np.max(np.array(model.trace)[:, 3:], axis=0), flush=True)


def generate(folder, workers, cases=("matched", "strong", "off")):
    with ProcessPoolExecutor(workers) as pool:
        tasks = [pool.submit(run, folder, case, n, s) for case in cases
                 for n in STEPS if case == "matched" or n == min(STEPS) for s in SIGNS]
        for f in tasks:
            f.result()


def repeat(folder, workers):
    """Remove only the explicit velocity filter."""
    with ProcessPoolExecutor(workers) as pool:
        jobs = [pool.submit(run, folder, "matched", min(STEPS), s, rate=0) for s in SIGNS]
        for job in jobs:
            job.result()


def baseline(folder, workers):
    """Replay the failed original and refinement runs separately."""
    with ProcessPoolExecutor(workers) as pool:
        jobs = [pool.submit(run, folder, case, n, s, original=True)
                for n in ORIGINAL for case in ("matched", "off", "strong")
                if n == min(ORIGINAL) or case == "matched" for s in SIGNS]
        for job in jobs:
            job.result()
