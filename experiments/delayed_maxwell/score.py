"""Replayable decisions for the delay and closed meridian protocols."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import background as bg, meridian as ring, ports

HERE = Path(__file__).parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def array(a, shape):
    x = np.asarray(a, dtype=float)
    require(x.shape == shape and np.isfinite(x).all(), "invalid shape or nonfinite")
    return x


def collect(root, which):
    names = ring.NAMES if which == "ring" else (*bg.CASES, "static")
    layout = (dict(starts=ports.STARTS.tolist(), columns=["I", "T", "R", "W", "E"])
              if which == "ports" else
              dict(centers=list(ring.CENTERS), times=list(ring.TIMES),
                   columns=["left_out", "right_out", "W", "E", "left_in", "right_in",
                            "W_collar", "E_collar"]))
    out = dict(background=bg.checks(root), rows={}, **layout)
    for name in names:
        out["rows"][name] = [json.loads((root/f"{which}_{name}_{n}.json").read_text())
                             for n in bg.GRIDS]
    return out


def validate(data):
    require(set(data["background"]) == set(bg.CASES), "missing history")
    for name, (energy, sign) in bg.CASES.items():
        entry = data["background"][name]
        require(0 <= entry["log_difference"] < .001, "radii disagree")
        for n, r in zip(bg.GRIDS, entry["grids"], strict=True):
            errors = array(r["maxima"], (3,))
            require((r["n"], r["case"], r["X"], r["sign"]) == (n, name, energy, sign)
                    and r["equal"] is True and 0 < r["reserve"] <= 1
                    and 0 <= r["flux"] < 1e-10 and abs(r["energy"]/(energy*bg.WEAK)-1) < 1e-8
                    and errors.min() >= 0 and errors.max() < 1e-6, "background gate")
    for name, pair in data["rows"].items():
        for n, r in zip(bg.GRIDS, pair, strict=True):
            require(r["name"] == name and r["n"] == n, "wrong record")


def rms(z):
    return float(np.sqrt(np.mean(z*z)))


def predict(y, design, indices):
    train, test = indices[indices % 2 == 0], indices[indices % 2 == 1]
    w, _, rank, _ = np.linalg.lstsq(design[train], y[train], rcond=None)
    size = rms(y[test])
    if rank < design.shape[1] or size <= .0001:
        return None
    residual = y[test]-design[test]@w
    return dict(coefficients=w.tolist(), rms=rms(residual), ratio=rms(residual)/size,
                signal=size, residual=residual.tolist())


def fit(through):
    p, m, up, down = through
    y, e, symmetric = m-p, up-p, (up-down)/2
    all_rows = np.arange(len(p))
    timing = np.gradient(p, .1)
    design = np.column_stack((np.ones(len(p)), symmetric, timing))
    # Post-registration diagnostic. Allow even the evaluation data to
    # choose the best possible coefficients in this fixed three-column span.
    best, _, rank, _ = np.linalg.lstsq(design[1:-1], y[1:-1], rcond=None)
    size = rms(y[1:-1])
    floor = (rms(y[1:-1]-design[1:-1]@best)/size
             if rank == 3 and size > .0001 else None)
    correlation = (float(np.corrcoef(y, e)[0, 1]) if min(y.std(), e.std()) > 0 else None)
    return dict(phase_mean=float(y.mean()), phase_rms=rms(y), energy_mean=float(e.mean()),
                energy_rms=rms(e), correlation=correlation,
                interior_floor=floor, forward=predict(y, e[:, None], all_rows),
                centered=predict(y, symmetric[:, None], all_rows),
                with_clock=predict(y, design, all_rows[1:-1]))


def above(a, b, cutoff, ratio=False):
    if a is None or b is None or (ratio and abs(a-b) > .02):
        return None
    return bool(b > cutoff) if abs(b-cutoff) > 5*abs(a-b) else None


def port_score(data):
    validate(data)
    names = (*bg.CASES, "static")
    require(data["starts"] == ports.STARTS.tolist() and set(data["rows"]) == set(names)
            and data["columns"] == ["I", "T", "R", "W", "E"], "port layout")
    size = len(ports.STARTS)
    rows = [data["rows"][name] for name in names]
    peak = array([[r["peak"] for r in pair] for pair in rows], (5, 2, size))
    require(peak.min() >= 0 and peak.max() < .00005, "port imbalance")
    errors = []
    for name, pair in zip(names, rows):
        if name == "lower":
            continue
        old = json.loads((HERE.parent/"finite_width"/f"{name}.json").read_text())
        for g, r in zip(("coarse", "fine"), pair):
            sample = array(r["original"], (5,))
            errors.append(abs(sample[1]-old[g]["waves"][2]["T"]))
    require(max(errors) < .00002, "failed original control")
    out = dict(peak=float(peak.max()), replay_error=float(max(errors)))
    for cut in ("deadline", "age"):
        a = array([[r[cut] for r in pair] for pair in rows], (5, 2, size, 5))
        incident, t, r, w, left = np.moveaxis(a, -1, 0)
        require(np.min([t, r, left]) >= 0 and np.min(t+r) > 0
                and np.max(abs(incident-1)) < 1e-8 and np.max(abs(w[-1])) == 0
                and np.all(abs(t+r+left-w-incident) <= peak+1e-12), "port budget")
        diff = np.max(abs(a[:, 1]-a[:, 0]))
        require(diff < .0002, "port refinement")
        phase = t[1]-t[0]
        margin = np.maximum(.0001, 5*np.maximum(abs(phase[1]-phase[0]), peak[:2, 1].sum(axis=0)))
        positive, negative = phase[1] > margin, phase[1] < -margin
        models = [fit(t[:4, g]) for g in range(2)]
        ratios = {}
        for test, cutoff in (("forward", .5), ("centered", .5), ("with_clock", .4)):
            values = [m[test]["ratio"] if m[test] else None for m in models]
            ratios[test] = above(*values, cutoff, ratio=True)
        amp = above(*(m["phase_rms"] for m in models), .001)
        both = positive.any() and negative.any()
        verdict = amp if both else (None if not (positive | negative).all() else False)
        share = t/(t+r)
        out[cut] = dict(models=models, resolved_positive=int(positive.sum()),
                        resolved_negative=int(negative.sum()), sign_and_rms=verdict,
                        residual_tests=ratios, max_grid_change=float(diff),
                        phase=phase[1].tolist(), energy=(t[2, 1]-t[0, 1]).tolist(),
                        share_shift=(share[1, 1]-share[0, 1]).tolist())
    return out


def ring_score(data):
    validate(data)
    require(data["centers"] == list(ring.CENTERS) and data["times"] == list(ring.TIMES)
            and set(data["rows"]) == set(ring.NAMES) and data["columns"] == [
                "left_out", "right_out", "W", "E", "left_in", "right_in", "W_collar", "E_collar"],
            "meridian layout")
    rows = [data["rows"][name] for name in ring.NAMES]
    length = array([[r["length"] for r in pair] for pair in rows], (4, 2))
    require(np.ptp(length) < 1e-10 and 4*length.min()-1.35 > 4, "long path")
    peak = array([[[r[k] for k in ("global_error", "collar_error")]
                   for r in pair] for pair in rows], (4, 2, 2, 2))
    require(peak.min() >= 0 and peak.max() < .00015, "meridian imbalance")
    a = array([[r["samples"] for r in pair] for pair in rows], (4, 2, 2, 3, 8))
    left, right, work, total, back, incoming, local, inside = np.moveaxis(a, -1, 0)
    flows = a[..., [0, 1, 4, 5]]
    require(flows.min() >= 0 and np.diff(flows, axis=3).min() >= -1e-12
            and total.min() >= 0 and inside.min() >= 0 and np.all(inside <= total+1e-10)
            and np.all(work[-1] == 0) and np.all(local[-1] == 0)
            and np.all(abs(total-work-1) <= peak[:, :, 0, :, None]+1e-12)
            and np.all(abs(inside+left+right-back-incoming-local) <= peak[:, :, 1, :, None]+1e-12),
            "meridian budget")
    diff = np.max(abs(a[:, 1]-a[:, 0]))
    require(diff < .0005, "meridian refinement")
    net = left-back
    change = net[1]-net[0]
    budget = peak[:2, 1].max(axis=1).sum(axis=0)
    bound = np.maximum(.0001, 5*np.maximum(abs(change[0]-change[1]), budget[:, None]))
    signs = np.where(abs(change[1]) > bound, np.sign(change[1]), 0).astype(int)
    passed = [above(*back[j, :, i, -1], .01) for j in (0, 1) for i in (0, 1)]
    return dict(peak=float(peak.max()), max_grid_change=float(diff), phase=change[1].tolist(),
                energy=(net[2, 1]-net[0, 1]).tolist(), net=net[:, 1].tolist(),
                thresholds=bound.tolist(), signs=signs.tolist(),
                resolved_at_four=True if signs[:, 0].any() else None,
                opposite_at_four=bool(signs[0, 0] != signs[1, 0]) if signs[:, 0].all() else None,
                reverse_at_eight=False if False in passed else (None if None in passed else True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("kind", choices=("ports", "ring"))
    parser.add_argument("--root", type=Path, help="score a new run and write the archive there")
    args = parser.parse_args()
    name = args.kind+".json"
    data = collect(args.root, args.kind) if args.root else json.loads((HERE/name).read_text())
    result = (port_score if args.kind == "ports" else ring_score)(data)
    if args.root:
        (args.root/name).write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    print(json.dumps(result, allow_nan=False, indent=2))
