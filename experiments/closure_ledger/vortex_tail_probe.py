"""Higher radial orders from the archived 3b handoffs. See docs/vortex_tail.md."""
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_regularity_probe as reg
from geometrodynamics.bulk import vortex_tail as tail
from geometrodynamics.waves.vortex_packet import K, MU

ROOT = reg.ROOT
SAVED = ROOT/"runs/20261227_vortex_regularity_probe"
CASES = ((10, .05, 1), (12, .05, 1), (12, .025, 1), (12, .025, 64))


class Replay(reg.Disk):
    """Represent the same polynomial in z/stretch², keeping the original fit."""

    def __init__(self, p, initial, clock, stretch):
        self.radius = 3.*stretch
        super().__init__(p, initial*float(stretch)**(2*np.arange(initial.shape[-1])), clock)

    def rhs(self, state, constraints=False):
        return super().rhs(state, constraints, radius=self.radius)


def axis_ok(model, T, q, v):
    # Pointwise choice H=1. The electric velocity is already divided by T.
    return bool(0 < T <= 1.e-19 and q[0] == q[1] and np.exp(q[0]) <= .2
                and T*np.exp(-3*q[2]) <= 15 and T*np.exp(-2*q[1]) <= 1.e-12
                and max(abs(q[4:7])) <= 100 and abs(q[7]-model.hc*q[6]) <= .4
                and -(v[1]+3*v[2]) >= .99 and max(abs(v[:3])) <= .41
                and max(abs(v[3:6])) <= 1 and abs(v[6]) <= 2 and abs(v[7]) <= .001)


def sample(model, state, scale):
    T = scale*model.clock(state)
    n = np.arange(state.shape[-1])
    q, v = state*(float(tail.RHO)*scale**2/(model.radius**2*T))**n
    v *= scale
    q[7, 1:] /= T
    v[7] /= T
    if not np.isfinite([q, v]).all():
        raise ArithmeticError("nonfinite rescaled coefficient")
    ratio = np.maximum(abs(q)*n**3/2, abs(v)*n**2)/float(tail.DELTA)
    occupancy = np.max(ratio/np.array(tail.WEIGHTS)[:, None], axis=0)
    force = T/float(tail.RHO)*(tail.feedback_matrix(*q[4:6, 0])@q[:, 9])
    return dict(T=T, axis=axis_ok(model, T, q[:, 0], v[:, 0]),
                retained=max(occupancy[1:9]), tail=occupancy[9:].tolist(),
                force=max(abs(force)/tail.WEIGHTS),
                electric_last=[q[7, -1], v[7, -1]],
                zeros=np.argwhere(state[:, :, 9:] == 0).tolist(),
                below_atol=int(np.count_nonzero(abs(state[:, :, 9:]) < 1.e-50)))


def simulate(p, n, incoming, degree, step, stretch):
    initial = reg.fit(*incoming, degree)[0]
    model = Replay(p, initial, incoming[1], stretch)
    if not (K == float(tail.K) and 0 <= MU <= 3 and 4 <= model.m2 <= 9
            and abs(model.hc) <= .036 and 0 <= model.q2 <= .009**2
            and abs(model.F) <= 3 and abs(model.lam) <= 1
            and 0 <= model.alpha <= 1.e7 and 0 <= model.vev2 <= 1):
        raise ValueError("parameters outside estimate")
    states, _ = model.integrate(reg.RADII[1:], step)
    if not np.allclose(np.exp(states[1:, 0, 2, 0])/model.b, reg.RADII[1:], atol=0, rtol=1.e-8):
        raise ArithmeticError("incorrect crossing")
    scale = -1/states[6, 1, 2, 0]
    return dict(n=n, degree=degree, step=step, stretch=stretch,
                late=[sample(model, states[i], scale) for i in reg.LATE])


def score(rows):
    if [(r["degree"], r["step"], r["stretch"]) for r in rows] != list(CASES):
        raise ValueError("missing or reordered run")
    if any(len(r["late"]) != 4 for r in rows):
        raise ValueError("missing late crossing")
    points = [p for r in rows for p in r["late"]]
    peaks = [max(max(p["tail"]) for p in r["late"]) for r in rows]
    ninth = [max(p["tail"][0] for p in r["late"]) for r in rows]
    if min(peaks+ninth) <= 0:
        raise ValueError("zero comparison scale")
    degree = abs(ninth[0]/ninth[1]-1)
    step = abs(peaks[1]/peaks[2]-1)
    basis = abs(peaks[2]/peaks[3]-1)
    checks = dict(axis=all(p["axis"] for p in points),
                  coefficients=max(peaks) <= 1 and max(p["retained"] for p in points) <= 1,
                  force=max(p["force"] for p in points) < 1.e-16,
                  degree=degree < .01, step=step < .01,
                  extra_basis=basis < .01 and not any(p["zeros"] for p in rows[3]["late"]))
    return dict(checks={k: bool(v) for k, v in checks.items()}, peak=peaks,
                relative_degree=degree, relative_step=step, relative_basis=basis)


def main(out):
    p, _ = reg.focus.opening.setup()
    result = dict(force_caps=list(map(float, tail.force_caps())),
                  margins=list(map(float, tail.inward_margins())),
                  feedback_bound=float(tail.feedback_bound()), continuum_verified=False, grids=[])
    for n in (96, 128):
        data = json.loads((SAVED/f"slices_{n}.json").read_text())
        incoming, _ = reg.inputs(p, data, reg.parent(n))
        rows = [simulate(p, n, incoming, *case) for case in CASES]
        result["grids"].append(dict(n=n, summary=score(rows), runs=rows))
    out.mkdir(parents=True, exist_ok=True)
    (out/"probe.json").write_text(json.dumps(result, indent=1, allow_nan=False)+"\n")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"runs/vortex_tail_probe")
    main(parser.parse_args().out)
