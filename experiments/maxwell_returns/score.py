"""Classify net redistribution with the preregistered return and accuracy gates."""
import argparse
import json
from pathlib import Path

import numpy as np

from experiments.delayed_maxwell.score import array, require, validate, HERE as PREVIOUS
from .history import END, bg
from .run import GRIDS
from .solver import COLUMNS, ring

HERE = Path(__file__).parent
TIMES = [0, 3000, 4000, 5000, 8000, 14067, 15067, 16067, 25134, END]
MAIN = [4000, 15067, END]
LABELS = ("reversed", "largely canceled", "partly canceled", "preserved", "amplified")
BOUNDARIES = (-.25, .25, .75, 1.25)
OBS = ("cut_energy", "pole_energy", "cut_charge", "pole_charge", "left_inventory")


def quantities(a):
    """Energy is in initial units. Normalize each signed current by its launch charge."""
    r = a.copy()
    norm = a[..., :1, 1]
    require(np.all(norm > 0), "nonpositive initial charge")
    for i in (1, 2, 9, 10, 11):
        r[..., i] /= norm
    return r


def residuals(r):
    e, q, part, work, _, _, _, _, _, _, mid, other = np.moveaxis(r, -1, 0)
    return np.stack((abs(e-1-work), abs(q-1), abs(part-mid+other)), axis=-1)


def read(root, name, m):
    row = json.loads((root/f"{name}_{m}.json").read_text())
    trace = np.array(row.pop("trace"))
    last = row["last"]
    good = trace[trace[:, 0] <= last/1000+1e-11]
    require(0 <= last <= END and good.shape == (last//5+1, 6)
            and np.isfinite(good).all() and np.allclose(good[:, 0], np.arange(len(good))*.005,
                                                       rtol=0, atol=1e-11)
            and good[:, 3:].min() >= 0, "history coverage")
    row["maxima"] = good[:, 3:].max(axis=0).tolist()
    row["failed_sample"] = trace[-1].tolist() if len(trace) > len(good) else None
    rec = np.load(root/f"flux_{name}_{m}.npy")
    require(rec.shape == (last+1, 2, len(COLUMNS)) and np.isfinite(rec).all(), "wave coverage")
    times = [t for t in TIMES if t <= last]
    raw = rec.transpose(1, 0, 2)
    peaks = np.maximum.accumulate(residuals(quantities(raw)), axis=1)
    out = dict(n=m, name=name, mesh=list(GRIDS[m]), samples=raw[:, times].tolist(),
               peaks=peaks[:, times].tolist())
    return row, good, out


def collect(root, refined=None):
    data = dict(times=TIMES, columns=list(COLUMNS), centers=list(ring.CENTERS),
                rows={}, background={})
    for name in bg.CASES:
        phase = name in ("plus", "minus")
        folder = refined if phase and refined else root
        grids, traces, pair = zip(*(read(folder, name, m) for m in GRIDS))
        require(all(g.get("refine", False) == bool(phase and refined) for g in grids),
                "wrong time integrator")
        count = min(map(len, traces))
        diff = abs(traces[0][:count, 1:3]-traces[1][:count, 1:3]).max()
        data["rows"][name] = list(pair)
        data["background"][name] = dict(grids=list(grids), log_difference=float(diff))
    return data


def margin(values, errors, floor=.00002):
    """Contrast on the two grids, with the sum of the two fine budget errors."""
    return max(floor, 5*abs(values[1]-values[0]), 5*errors)


def compare(now, start, err, first_err, factor):
    difference = now-factor*start
    limit = margin(difference, err+abs(factor)*first_err)
    if abs(difference[1]) <= limit:
        return None
    return bool(difference[1] > 0)


def classify(now, start, err, first_err):
    if abs(start[1]) <= margin(start, first_err, .0001):
        return None
    sign = np.sign(start[1])
    tests = [compare(sign*now, sign*start, err, first_err, b) for b in BOUNDARIES]
    return None if None in tests else LABELS[sum(tests)]


def observations(r):
    return np.stack([r[..., 4]-r[..., 6], r[..., 8], r[..., 9], r[..., 10], r[..., 2]], axis=-1)


def validate_case(data, name):
    pair = data["rows"][name]
    grids = data["background"][name]["grids"]
    require(len({r.get("refine", False) for r in grids}) == 1, "mixed time integration")
    values, errors = [], []
    for row, meta in zip(pair, grids, strict=True):
        last = meta["last"]
        require(isinstance(last, int) and 8000 <= last <= END
                and row["mesh"] == list(GRIDS[row["n"]]), "coverage")
        size = sum(t <= last for t in TIMES)
        r = quantities(array(row["samples"], (2, size, 12)))
        peak = array(row["peaks"], (2, size, 3))
        require(np.all(peak >= 0) and peak.max() < .00015
                and np.all(np.diff(peak, axis=1) >= 0)
                and np.all(residuals(r) <= peak+1e-12), "conservation")
        flow = r[:, :, 4:8]
        require(np.max(abs(r[:, 0, 2:])) < 1e-10 and np.min(r[..., 0]) > 0
                and np.max(abs(r[:, 0, 0]-1)) < 1e-10 and np.min(flow) >= 0
                and np.all(np.diff(flow, axis=1) >= -1e-12), "invalid ledger")
        values.append(r)
        errors.append(peak)
    size = min(r.shape[1] for r in values)
    r = np.stack([a[:, :size] for a in values])
    change = max(abs(r[1]-r[0]).max(), abs(np.diff(observations(r), axis=0)).max())
    require(change < .0005, "wave refinement")
    replay = None
    if name != "lower":
        old = json.loads((PREVIOUS/"ring.json").read_text())["rows"][name]
        reference = np.array([row["samples"] for row in old])[:, :, [0, 2]]
        replay = abs(observations(r)[:, :, [TIMES.index(k) for k in (4000, 8000)], 0]
                     -(reference[..., 0]-reference[..., 4])).max()
        require(replay < .0001, "first crossing replay")
    return r, errors[1][:, :size], dict(change=float(change),
                                      replay=None if replay is None else float(replay))


def encounter(inward, err):
    checks = []
    for flow, noise in zip(inward, err):
        limit = margin(flow, noise)
        checks.append(None if abs(flow[1]-.01) <= limit else bool(flow[1] > .01))
    return False if False in checks else (None if None in checks else True)


def summarize(data):
    require(data["times"] == TIMES and data["centers"] == list(ring.CENTERS)
            and data["columns"] == list(COLUMNS) and set(data["rows"]) == set(bg.CASES),
            "wrong experiment")
    validate(data)
    require(len({g.get("refine", False) for k in ("plus", "minus")
                 for g in data["background"][k]["grids"]}) == 1, "unmatched histories")
    runs, errors, checks = {}, {}, {}
    for name in bg.CASES:
        runs[name], errors[name], checks[name] = validate_case(data, name)
    size = min(runs[k].shape[2] for k in ("plus", "minus"))
    p, m = (runs[k][:, :, :size] for k in ("plus", "minus"))
    delta = observations(m)-observations(p)
    noise = errors["plus"][:, :size]+errors["minus"][:, :size]
    results = []
    for c in range(2):
        a = TIMES.index(MAIN[0])
        rows = []
        growth = []
        for b in [TIMES.index(t) for t in MAIN if t in TIMES[:size]][1:]:
            inc = np.array([v[:, c, b, 6:8]-v[:, c, a, 6:8] for v in (p, m)])
            hits = encounter(inc.sum(axis=-1),
                             [errors[k][c, b, 0]+errors[k][c, a, 0] for k in ("plus", "minus")])
            table = {}
            for j, key in enumerate(OBS):
                y = delta[:, c, :, j]
                err = noise[c, :, 0] if j < 2 else noise[c, :, 1:].max(axis=-1)
                i = TIMES.index(MAIN[0])
                verdict = classify(y[:, b], y[:, i], err[b], err[i]) if hits else None
                table[key] = dict(first=float(y[1, i]), cumulative=float(y[1, b]),
                                  increment=float(y[1, b]-y[1, a]), outcome=verdict)
                if j == 0:
                    sign = np.sign(y[1, i])
                    growth.append(compare(sign*y[:, b], sign*y[:, a], err[b], err[a], 1.25)
                                  if hits and verdict is not None else None)
            rows.append(dict(time=TIMES[b]/1000, inward=inc[:, 1].tolist(),
                             encounter=hits, transport=table))
            a = b
        sustained = False if False in growth else (True if growth == [True, True] else None)
        results.append(dict(windows=rows, sustained=sustained,
                            shifts=delta[1, c].tolist()))
    count = min(r.shape[2] for r in runs.values())
    controls = [observations(runs[k][1, :, :count])[..., 0] for k in bg.CASES]
    base, _, up, down = controls
    labels = [row["transport"]["cut_energy"]["outcome"] for result in results
              for row in result["windows"]]
    reversal = True if "reversed" in labels else (False if len(labels) == 4 and None not in labels
                                                  else None)
    sustained = [r["sustained"] for r in results]
    no_common_growth = True if False in sustained else (None if None in sustained else False)
    return dict(checks=checks, times=TIMES[:size], observables=OBS, results=results,
                reversal=reversal, no_common_growth=no_common_growth,
                energy_control=dict(times=TIMES[:count], raised=(up-base).tolist(),
                                    lower=(down-base).tolist(), centered=((up-down)/2).tolist()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path)
    parser.add_argument("--refined", type=Path, help="replace both phase runs with DOP853")
    parser.add_argument("--archive", default="returns.json")
    args = parser.parse_args()
    archive = args.archive
    data = collect(args.root, args.refined) if args.root else json.loads((HERE/archive).read_text())
    result = summarize(data)
    if args.root:
        (args.root/archive).write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    print(json.dumps(result, allow_nan=False, indent=2))
