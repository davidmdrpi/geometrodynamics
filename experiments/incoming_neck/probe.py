"""Incoming shell replay. See docs/incoming_neck_protocol.md for the gates."""
import json
from itertools import groupby
from pathlib import Path

import numpy as np

from .evolve import Waves
from .launch import Launch

FIRST = np.arange(161)*.005
GRIDS = ((144, 6), (192, 8))
WEAK = ((128, 4), (160, 5))
COLUMNS = "t log_tip rate phi Pi phi_t Pi_t electric b2C b2M axis".split()


def simulate(launch, n, steps, damping, sine, long):
    times = FIRST
    if long:
        circuit = 2*launch.X
        times = np.r_[FIRST, np.arange(.805, circuit, .005), FIRST+circuit]
    solver = Waves(launch, n, damping, sine)
    return np.stack([solver.evolve(sign, times, steps) for sign in (1, -1)])


def diagnostics(z):
    if not np.isfinite(z).all():
        raise ValueError("non-finite evolution")
    early = abs(z[:, :25, 1:8]).max(axis=(0, 1))
    errors = abs(z[:, :, 8:]).max(axis=(0, 1))
    return dict(early=early.tolist(), errors=errors.tolist(),
                quiet=bool(max(early[:2]) < 1e-9 and max(early[2:]) < 1e-8),
                resolved=bool(max(errors) < 1e-7))


def opposite(a, b, floor):
    """Longest consecutive run, applying the refinement margin to each sign."""
    valid = (a[0]*a[1] < 0) & np.all(abs(a) > np.maximum(floor, 5*abs(a-b)), axis=0)
    return max((sum(1 for _ in group) for ok, group in groupby(valid) if ok), default=0)


def comparison(pair):
    coarse, fine = pair
    if fine.shape != (2, len(FIRST), len(COLUMNS)) or coarse.shape != fine.shape:
        raise ValueError("expected both signs on one complete window")
    for z in pair:
        np.testing.assert_allclose(z[:, :, 0]-z[:, :1, 0], [FIRST, FIRST], atol=1e-12, rtol=0.)
    # 0.15 to 0.80, then the stricter total-motion window 0.30 to 0.75.
    diff = [r[0, 30:, 1]-r[1, 30:, 1] for r in pair]
    peak = max(abs(diff[1]))
    error = max(abs(diff[1]-diff[0]))
    a, b = fine[:, 60:151], coarse[:, 60:151]
    return dict(peak=peak, change=error, detected=bool(peak > max(1e-10, 20*error)),
                peak_offset=FIRST[30+np.argmax(abs(diff[1]))],
                refinement=abs(fine-coarse).max(axis=(0, 1))[1:8].tolist(),
                displacement_run=opposite(a[..., 1], b[..., 1], 1e-10),
                rate_run=opposite(a[..., 2], b[..., 2], 1e-9),
                range_log=np.stack([a[..., 1].min(1), a[..., 1].max(1)], axis=1).tolist(),
                peaks=abs(fine[:, :, 1:8]).max(axis=1).tolist(),
                final=fine[:, -1, 1:8].tolist())


def describe(l):
    twice = Launch(l.amplitude, bool(l.h), cells=16384)
    return dict(amplitude=l.amplitude, h=l.h, k=l.k, residual=l.residual,
                half_flux=l.period, withdrawal=l.withdrawal, inward=l.inward,
                energy=l.energy, minimum_B2_ratio=l.min_fraction,
                k_change=abs(l.k-twice.k), period_change=abs(l.period-twice.period))


def run(solve=simulate):
    full, half, off = Launch(), Launch(.002), Launch(coupled=False)
    rows = dict(columns=COLUMNS, X=full.X, static_errors=full.p['errors'],
                mass=full.p['mass_vector'], launches=list(map(describe, (full, half, off))))

    def batch(name, l, grids=GRIDS, damping=0, sine=False):
        traces = [solve(l, n, steps, damping, sine, l is full) for n, steps in grids]
        first = [z[:, :161] for z in traces]
        row = rows[name] = dict(grids=grids, damping=damping, sine=sine,
                                first_checks=list(map(diagnostics, first)),
                                first=comparison(first))
        if l is full:
            row["all_checks"] = list(map(diagnostics, traces))
            for z in traces:
                np.testing.assert_allclose(z[:, -161, 0], 2*l.X, rtol=0., atol=1e-12)
            if all(x["resolved"] for x in row["all_checks"]):
                row["return"] = comparison([z[:, -161:] for z in traces])
        return traces

    batch("full", full)
    batch("half", half)
    batch("off", off)
    rows["ratio"] = rows["full"]["first"]["peak"]/rows["half"]["first"]["peak"]
    strong = batch("viscosity", full, damping=20)
    weak = batch("galerkin", full, WEAK, 5, True)
    double = solve(full, *GRIDS[0], 40, False, True)
    rows["double_damping"] = diagnostics(double)
    rows["damping_change"] = abs(strong[0]-double).max(axis=(0, 1))[1:8].tolist()
    rows["method_change"] = abs(strong[1]-weak[1]).max(axis=(0, 1))[1:8].tolist()
    return rows


if __name__ == "__main__":
    Path(__file__).with_name("results.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
