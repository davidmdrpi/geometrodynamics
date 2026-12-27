"""Absolute force budgets on the verified local sequences of the vortex focus study."""

from dataclasses import asdict
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_focus_probe as focus
from geometrodynamics.bulk.vortex_bounds import Axis, Envelope, evaluate, tail

ROOT = Path(__file__).parent


class Capture:
    """Sample accepted steps from b/16 onward, including both endpoints."""

    def __init__(self):
        self.points = []
        self.events = []

    def __call__(self, m, y, v, dt, event):
        if not self.points and event != 6:
            return
        if event is not None:
            self.events.append(len(self.points))
        tip = m.tip[0]
        # Remove a constant before differentiation to reduce cancellation
        # when the flux is almost frozen on a very small patch.
        dxx = (y-y[:, :1])@(tip@m.D2[0])
        self.points.append(np.r_[dt, y@tip, v@tip, dxx, m.rhs(y, v)@tip])

    def arrays(self):
        return dict(points=np.asarray(self.points), events=np.asarray(self.events))


def replay(model, seed, variant):
    capture = Capture()
    row = focus.follow(model, seed, variant, observer=capture)
    if row["reason"] != "complete":
        raise ArithmeticError("incomplete continuation")
    return row, capture.arrays()


COSTS = ("spatial", "static", "masses", "kinetic", "mixing")
TAIL_KEYS = ("T", "N", "radius", "du", "dr", "E", "Y", "phi", "B", "A")
TAIL_INDEX = 19-4


def analyse(a, capture, env=Envelope()):
    points, events = capture["points"], capture["events"]
    if (not np.isfinite(points).all() or np.any(points[1:, 0] <= 0)
            or len(events) != 19 or events[0] != 0 or events[-1] != len(points)-1
            or np.any(np.diff(events) <= 0)):
        raise ValueError("incomplete or nonfinite sample set")
    r = evaluate(a, *np.split(points[:, 1:].T, 4))
    if (not np.allclose(r["radius"][events]/a.b, 2.**-np.arange(4, 23), atol=0, rtol=1e-9)
            or not np.all(r["dr"] < 0)):
        raise ValueError("missed inward crossing")

    def steps(f):
        rate = f/r["T"]
        return (rate[..., 1:]+rate[..., :-1])*(points[1:, 0]/2)

    def cumulative(increments):
        return np.r_[0., np.cumsum(increments)]

    B, A = r["B"], r["A"]
    dB, dA = steps(r["dB"]), steps(r["dI"]/(2*A))
    # Conservative bookkeeping: charge all stepwise balance defects even
    # though the projected acceleration discrepancy can already explain part.
    defects = abs(np.diff(B)-dB)+abs(np.diff(A)-dA)
    terms = steps(r["terms"])
    source = cumulative(terms.sum(axis=0))
    projection = cumulative(steps(r["numerical"]))
    closure = cumulative(defects)
    cost = source+projection+closure
    if not np.isfinite(cost).all() or np.any(B-A < B[0]-A[0]-cost-1e-12):
        raise ArithmeticError("invalid margin ledger")
    signed = dict(B=B[-1]-B[0], B_integral=sum(dB), A=A[-1]-A[0], A_integral=sum(dA))
    j = events[TAIL_INDEX]
    start = {key: r[key][j] for key in TAIL_KEYS}
    future = tail(a, start, env)
    # Even the unweighted maximum suffices to check a nondecreasing envelope
    # on this sampled interval. No extrapolation beyond the last point.
    observed = dict(spatial=max(r["TG"][j:]), flux=max(r["TH"][j:]),
                    inward=min(-r["dr"][j:]), transverse=min(-r["du"][j:]),
                    norm=max(A[j:]), source_integral=sum(terms[:, j:].sum(axis=0)))
    bins = []
    for k, (lo, hi) in enumerate(zip(events[:-1], events[1:])):
        span = slice(lo, hi+1)
        bins.append(dict(halvings=k+5, samples=int(hi-lo), loss=cost[hi]-cost[lo],
                         source=source[hi]-source[lo], projection=projection[hi]-projection[lo],
                         closure=closure[hi]-closure[lo], margin=B[hi]-A[hi],
                         spatial=max(r["TG"][span]), flux=max(r["TH"][span])))
    return dict(steps=len(points)-1, initial=B[0]-A[0], final=B[-1]-A[-1],
                terms=dict(zip(COSTS, terms.sum(axis=1))), signed=signed,
                direct=sum(steps(r["force"])), source=source[-1],
                projection=projection[-1], closure=closure[-1], loss=cost[-1],
                start=start, tail=future, observed=observed, bins=bins)


def score(rows, env):
    if {r["variant"].split("_")[0] for r in rows} != set(focus.CONFIG) or len(rows) != 4:
        raise ValueError("missing resolution")
    if any(not np.isfinite([r["initial"], r["loss"]]).all()
           or r["initial"] <= 0 or r["loss"] < 0 for r in rows):
        raise ValueError("invalid costs")
    costs = [r["loss"] for r in rows]
    spread = (max(costs)-min(costs))/min(r["initial"] for r in rows)
    fraction = max(r["loss"]/r["initial"] for r in rows)
    witness = all(r["observed"]["spatial"] <= env.spatial and r["observed"]["flux"] <= env.flux
                  and min(r["observed"]["inward"], r["observed"]["transverse"]) > env.rate
                  and r["observed"]["norm"] < env.norm for r in rows)
    return dict(spread=spread, fraction=fraction, finite_pass=bool(fraction < .01 and spread < .001),
                samples_inside=bool(witness), conditional_close=all(r["tail"]["closes"] for r in rows))


def assemble(p, records):
    a, env = Axis.background(p), Envelope()
    results = []
    for phase in (0, 1):
        pair = [(row, cap) for row, cap in records if int(row["n"] > 100) == phase]
        verification = focus.judge([row for row, _ in pair])
        if verification["verified"] != focus.RADII or verification["extra"] != (phase == 0):
            raise ValueError("parent verification failed")
        rows = [dict(n=row["n"], variant=row["variant"], **analyse(a, cap, env))
                for row, cap in pair]
        results.append(dict(phase=phase, runs=rows, checks=score(rows, env)))
    return dict(axis=asdict(a), envelope=asdict(env), phases=results)


def save(data, out):
    out.mkdir(parents=True, exist_ok=True)
    (out/"probe.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def main(out):
    p, modes = focus.opening.setup()
    records = []
    for n in (80, 96, 112, 128):
        model, seed = focus.reconstruct(p, modes, n)
        for name in (["coarse"] if n in (80, 112) else ["fine", "buffer", "zoom"]):
            row, cap = replay(model, seed, name+("_extra" if n < 100 else ""))
            row["reduced"] = focus.reduction(row, p)
            records.append((row, cap))
    save(assemble(p, records), out)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_bounds_probe"))
    main(parser.parse_args().out)
