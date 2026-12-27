"""Carry a 3b radial series through the turnaround. See docs/vortex_regularity.md."""
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_focus_probe as focus
from geometrodynamics.bulk.vortex_bounds import Axis
from geometrodynamics.bulk.vortex_regularity import (
    Disk, acceleration, budgets, delay, errors, fit, profiles, scaled_curvature, start_values,
)

ROOT = Path(__file__).parent
PARENT = ROOT/"runs/20261226_vortex_focus_probe/probe.json"
RADII = focus.RADII
LATE = list(range(21, 25))


def parent(n):
    variant = ("fine" if n in (96, 128) else "coarse")+("_extra" if n < 100 else "")
    return next(r for r in json.loads(PARENT.read_text())["runs"]
                if r["variant"] == variant and r["n"] == n)


def capture(g, y, v):
    T = -1/(g.tip[0]@v[2])
    # Leave one outside sample as a check on the crop.
    x = profiles(g.p, g.spacing, y, v)[0]
    stop = np.count_nonzero(x <= 3*T)+1
    return dict(T=T, spacing=g.spacing, y=y[:, :stop].tolist(), v=v[:, :stop].tolist())


def slices(model, seed, ref):
    class Done(Exception):
        pass

    data = []

    def observe(g, y, v, dt, event):
        if event in (0, 1):
            data.append(capture(g, y, v))
            if event == 1:
                raise Done

    try:
        focus.follow(model, seed, ref["variant"], observer=observe)
    except Done:
        return data
    raise ArithmeticError("missing initial or overlap slice")


def inputs(p, data, reference):
    if len(data) != 2:
        raise ValueError("two slices required")
    out = []
    for i, item in enumerate(data):
        h, T = item["spacing"], item["T"]
        y, v = np.asarray(item["y"]), np.asarray(item["v"])
        g = focus.Patch(p, h, .04)
        tip = g.tip[0, :y.shape[1]]
        if (not np.isclose(-1/T, reference["events"][i]["rt"], rtol=1.e-6)
                or abs(T*(tip@v[2])+1) > 1.e-10
                or abs(tip@y[2]-np.log(RADII[i])) > 1.e-9):
            raise ValueError("wrong handoff")
        profile = profiles(p, h, y, v)
        if not profile[0][-2] <= 3*T < profile[0][-1]:
            raise ValueError("incomplete disk")
        out.append((profile, T))
    return out


def compare(x, y):
    return np.linalg.norm(x-y)/np.linalg.norm(y)


def assess(model, states, ref, overlap):
    # states[0] is the reversal. For i >= 1 the indices match focus.RADII.
    if (len(states) != len(RADII) or not np.isfinite(states).all()
            or not np.allclose(np.exp(states[1:, 0, 2, 0])/model.b, RADII[1:], rtol=1.e-8, atol=0)
            or np.any(states[:, 1, 2, 0] >= 0) or abs(states[0, 1, 1, 0]) > 1.e-9):
        raise ValueError("incomplete crossing sequence")
    rev = np.exp(states[0, 0, 2, 0])/model.b
    scale = -1/states[6, 1, 2, 0]
    constraint = np.max([errors(model, s) for s in [model.initial, *states]], axis=0)
    check, T = overlap
    w = fit(check, T, model.initial.shape[-1]-1)[0]
    # Compare physical derivatives in a common unit even for a small clock mismatch.
    match = compare(scaled_curvature(states[1], model.clock(states[1]))*T/model.clock(states[1]),
                    scaled_curvature(w, T))
    clock = model.clock
    sigma = delay(states[6], clock(states[6]))
    axis = Axis.background(model.p)
    late = []
    for i in [0]+LATE:
        state = states[i]
        predicted = -sigma*state[1, [1, 2, 6], 0]*scale
        measured = scaled_curvature(state, clock(state))*scale
        # Exploratory checks for the same shift through fourth order.
        ix = [1, 2, 6]
        acc = acceleration(model, state)[ix, 0]
        mixed = 2*state[1, ix, 1]/(9*clock(state))
        fourth = 24*state[0, ix, 2]/(81*clock(state)**2)
        local = delay(state, clock(state))
        late.append(dict(local_delay=local,
                         aligned_error=compare(-local*state[1, ix, 0]*scale, measured),
                         mixed_error=compare(-sigma*acc, mixed),
                         fourth_error=compare(3*sigma**2*acc, fourth),
                         radius=rev if i == 0 else RADII[i], predicted=predicted.tolist(),
                         measured=measured.tolist(), delay_error=compare(predicted, measured),
                         **budgets(axis, state, clock(state), scale)))
    start = start_values(axis, states[LATE[0]], scale, late[1]["T"])
    return dict(start=start, reversal=rev, reversal_error=abs(rev/ref["events"][-1]["reversal"]-1),
                constraints=constraint.tolist(), overlap_error=match, clock_scale=scale,
                delay=sigma, at_reversal=late[0], late=late[1:])


def simulate(p, n, data, degree, step):
    ref = parent(n)
    incoming, overlap = inputs(p, data, ref)
    state, slip, cells = fit(*incoming, degree)
    model = Disk(p, state, incoming[1])
    states, calls = model.integrate(RADII[1:], step)
    return dict(n=n, degree=degree, step=step, slip=slip, cells=cells, calls=calls,
                **assess(model, states, ref, overlap))


def cases(n):
    return [(4, .05), (6, .05)]+([(8, .05), (6, .025)] if n in (96, 128) else [])


def score(rows, fine):
    expected = {(n, d, h) for n in (fine-16, fine) for d, h in cases(n)}
    if (len(rows) != len(expected) or {(r["n"], r["degree"], r["step"]) for r in rows} != expected):
        raise ValueError("missing or duplicate resolution")
    json.dumps(rows, allow_nan=False)
    points = [p for r in rows for p in r["late"]]
    for row in rows:
        if [p["radius"] for p in row["late"]] != [RADII[i] for i in LATE]:
            raise ValueError("missing late samples")

    def in_box(s):
        return (s["B"] >= .6 and 0 <= s["A"] <= .4 and s["du"] <= -.25
                and 1.8e-7 <= s["radius"] <= 2.e-7 and 0 < s["T"] <= 1.e-19
                and s["T"]/s["radius"]**3 <= 15 and 0 < s["N"] <= .2
                and abs(s["Y"]) <= 1.e-10 and abs(s["E"]) <= 4 and abs(s["phi"]) <= 7)

    def maxima(r):
        return np.array([r["late"][0]["energy"], max(p["C"] for p in r["late"]),
                         max(p["TL"] for p in r["late"])])

    x = np.array([maxima(row) for row in rows])
    if np.min(x) <= 0:
        raise ValueError("invalid norm")
    spread = np.ptp(x, axis=0)/np.min(x, axis=0)
    checks = dict(overlap=max(r["overlap_error"] for r in rows) < .01,
                  reversal=max(r["reversal_error"] for r in rows) < .01,
                  constraints=max(max(r["constraints"]) for r in rows) < 1.e-4,
                  initial=all(in_box(r["start"]) for r in rows),
                  budgets=bool(max(x[:, 0]) <= 1.e-5 and max(x[:, 1]) <= 1.e7 and max(x[:, 2]) <= 100
                               and all(p["drive"] <= 1.e8 and p["TL_rest"] <= 99.999
                                       and p["TH"] <= 1.e-5 for p in points)),
                  variation=bool(max(spread) < .05),
                  delay=max(p["delay_error"] for p in points) < .05)
    return dict(checks={k: bool(v) for k, v in checks.items()}, spread=spread.tolist(),
                maxima=x.max(axis=0).tolist())


def save(out, rows):
    summary = [score([r for r in rows if r["n"] in (fine-16, fine)], fine) for fine in (96, 128)]
    result = dict(summary=summary, order=["initial_energy", "C", "TL"], runs=rows,
                  continuum_verified=False)
    (out/"probe.json").write_text(json.dumps(result, indent=1, allow_nan=False)+"\n")


def main(out, saved=None):
    out.mkdir(parents=True, exist_ok=True)
    p, modes = focus.opening.setup()
    rows = []
    for n in (80, 96, 112, 128):
        filename = f"slices_{n}.json"
        data = (json.loads((saved/filename).read_text()) if saved is not None
                else slices(*focus.reconstruct(p, modes, n), parent(n)))
        (out/filename).write_text(json.dumps(data, allow_nan=False)+"\n")
        for degree, step in cases(n):
            rows.append(simulate(p, n, data, degree, step))
    save(out, rows)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"runs/vortex_regularity_probe")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--saved", type=Path, default=ROOT/"runs/20261227_vortex_regularity_probe",
                        help="incoming and overlap slices (default: committed archive)")
    source.add_argument("--from-launch", action="store_true", help="reconstruct both original launches")
    args = parser.parse_args()
    if not args.from_launch and args.out.resolve() == args.saved.resolve():
        parser.error("choose an output separate from the incoming slices")
    main(args.out, None if args.from_launch else args.saved)
