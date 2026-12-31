"""Replay in a new directory. Summaries can also be regenerated from cached runs."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import background as bg, caustic, fan, score
from .verify import direct

HERE = Path(__file__).parent
BASE = (384, 512)
FINE = (512, 640)
TAGS = {"fan": (.30, 2.4), "receiver": (.28, 2.4), "late": (.30, 6.), "early": (.30, 3.8)}


def run_job(root, job):
    case, n, sign, damping = job
    bg.run(root, *job)
    key = bg.key(root, *job)
    modes = np.load(key.with_suffix(".npy"))
    for tag, (edge, horizon) in TAGS.items():
        if tag == "early" and (case != "matched" or damping != 20 or n not in BASE):
            continue
        if tag == "late" and not damping:
            continue
        size = round(1000*horizon)+1
        if size <= len(modes):
            result = fan.trace(modes[:size], 1 if n == 384 else 2, edge=edge)
            np.save(f"{key}_{tag}", result)
    if not damping and case in ("strong", "weak") and n in BASE:
        full = np.load(f"{key}_full.npy", mmap_mode="r")
        np.save(f"{key}_roots", caustic.series(full))


def rows(root, case, grids, damping):
    keys = [[bg.key(root, case, n, s, damping) for s in bg.SIGNS] for n in grids]
    data = [[json.loads(k.with_suffix(".json").read_text()) for k in pair] for pair in keys]
    for n, pair in zip(grids, data):
        for s, row in zip(bg.SIGNS, pair):
            if (row["n"], row["sign"], row["case"], row["damping"]) != (n, s, case, damping):
                raise ValueError("wrong background")
    return keys, data


def compare(root, case, grids, damping, tag, null_ok=True, cutoff=None):
    edge, end = TAGS[tag]
    if cutoff is not None:
        if not 0 < cutoff <= end:
            raise ValueError("bad cutoff")
        end = cutoff
    keys, data = rows(root, case, grids, damping)
    monitors = [[score.monitor(r, end) for r in pair] for pair in data]
    valid = all(m["valid"] for pair in monitors for m in pair)
    out = dict(monitors=monitors, continuation=[score.continuation(pair) for pair in zip(*data)])
    if any(m["end"] < end for pair in monitors for m in pair):
        return dict(out, passed=None, reason="background stopped early")
    runs = np.array([[np.load(f"{key}_{tag}.npy") for key in pair] for pair in keys])
    if cutoff is not None:
        # Keep the full-window energy bound, conservatively. Only event
        # labels and crossing times enter comparisons for unfinished rays.
        late = runs[..., 1] > end
        runs[..., 0][late] = 0
        runs[..., 1][late] = -1
        runs[..., 2][runs[..., 2] > end] = -1
    out.update(score.compare(runs, tag == "receiver", end, valid and null_ok))
    if case == "free":
        out["symmetry"] = all(score.control(pair) for pair in runs)
    if out["passed"] is not None and out["groups"]:
        checks, paths = [], []
        for key, row in zip(keys[-1], out["example"]):
            modes = np.load(key.with_suffix(".npy"))[:round(1000*end)+1]
            check, path = direct(modes, out["q"], edge, side=row[0])
            checks.append(check)
            paths.append(path)
        out["direct"] = checks
        if tag == "late":
            out["paths"] = paths
        error = abs(np.array(checks)-np.array(out["example"])[:, [1, 3]])
        if error[:, 0].max() >= .0001 or (tag == "receiver" and error[:, 1].max() >= .0001):
            out["passed"] = None
    if tag == "receiver" and case in ("strong", "matched"):
        keep = abs(fan.Q-(.97316 if case == "strong" else .97170)) <= .0005
        out["samples"] = np.column_stack([fan.Q[keep], runs[1, 0, keep, 3],
                                           runs[1, 1, keep, 3]]).tolist()
    return out


def extended(root, null_ok=True):
    out = compare(root, "strong", BASE, 20, "late", null_ok)
    checks = []
    for sign in bg.SIGNS:
        a, b = [bg.key(root, "strong", 384, sign, d) for d in (20, 40)]
        row = json.loads(b.with_suffix(".json").read_text())
        monitor = score.monitor(row, 6.)
        if monitor["valid"]:
            x, y = [np.load(f"{key}_late.npy") for key in (a, b)]
            checks.append(dict(monitor=monitor, summary=score.summary(y, 6.),
                               changed_sides=int(np.sum(x[:, 0] != y[:, 0])),
                               max_time_difference=float(abs(x[:, 1]-y[:, 1]).max())))
        else:
            checks.append(dict(monitor=monitor))
    return dict(out, double_filter=checks)


def radial(root):
    records = []
    for case in ("strong", "weak"):
        keys, data = rows(root, case, BASE, 0)
        if not all(score.monitor(r, 1.)["valid"] for pair in data for r in pair):
            return dict(P4=None, P5=None)
        records.append([[np.load(f"{k}_roots.npy") for k in pair] for pair in keys])
    return dict(times=caustic.TIMES.tolist(), roots=np.array(records).tolist(),
                quiet=caustic.series(np.zeros((1001, 2, 8, 8)))[:, 0].tolist(),
                **score.circles(records))


def measure(root, compact=False):
    out = {}
    controls = [compare(root, "free", FINE, 0, tag) for tag in ("fan", "receiver")]
    controls.append(compare(root, "free", BASE, 20, "late"))
    ok = all(c.get("symmetry") and c["passed"] is not None for c in controls)
    out["controls"] = dict(zip(("fan", "receiver", "late"), controls))
    out["extended"] = extended(root, ok)
    selections = [
            ("strong", BASE, 0), ("strong", FINE, 0), ("weak", BASE, 0),
            ("matched", BASE, 0), ("matched", FINE, 0), ("matched", (800, 960), 0),
            ("matched", BASE, 20), ("matched", FINE, 20), ("strong", BASE, 20)]
    primary = [("strong", FINE, 0), ("weak", BASE, 0), ("matched", FINE, 20)]
    for case, grids, damping in (primary if compact else selections):
        for tag in ("fan", "receiver"):
            label = f"{case}_{grids[0]}_{grids[1]}_{damping}_{tag}"
            result = compare(root, case, grids, damping, tag, ok)
            if not compact:
                out[label] = result
            if (case, grids, damping) in primary:
                out[case+"_"+tag] = result
            if not compact and case in ("matched", "strong") and not damping:
                limit = 2.1 if grids == (800, 960) else 2.
                out[f"{case}_{grids[0]}_{grids[1]}_{tag}_{limit}"] = compare(
                    root, case, grids, damping, tag, ok, cutoff=limit)
    if not compact:
        for tag in ("early", "late"):
            out["matched_"+tag] = compare(root, "matched", BASE, 20, tag, ok)
    out["circle"] = radial(root)
    if compact:
        return out
    static = fan.trace(np.zeros((2401, 2, 2)), 2)
    if np.any(static[:, 0]*(fan.Q-1) < 0):
        raise ValueError("wrong static exit")
    out["static"] = score.summary(static, 2.4)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cached", action="store_true")
    parser.add_argument("--compact", action="store_true", help="write the primary archive only")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    root = args.directory
    if not args.cached:
        root.mkdir(parents=True)
        with ProcessPoolExecutor(args.workers) as pool:
            tasks = [pool.submit(run_job, root, job) for job in bg.jobs()]
            for future in tasks:
                future.result()
    (root/"results.json").write_text(json.dumps(measure(root, args.compact), allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main()
