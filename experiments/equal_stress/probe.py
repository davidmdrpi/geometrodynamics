"""Registered two-grid exit test with positive and decoupled controls."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from experiments.neck_transmission import background as bg, fan, score
from experiments.neck_transmission.verify import direct

from .run import STEPS, generate, repeat


def read(root, case, n, sign, rate=40):
    path = root/f"{case}_{n}_{sign}"
    row = json.loads(path.with_suffix(".json").read_text())
    if (row["case"], row["n"], row["sign"]) != (case, n, sign):
        raise ValueError("wrong cache")
    if row["original"] or row["rate"] != rate:
        raise ValueError("wrong solver")
    data = np.load(path.with_suffix(".npy"), mmap_mode="r")
    if data.shape != (5*len(row["trace"])-4, 2, n) or not np.isfinite(data).all():
        raise ValueError("invalid optical history")
    return row, data


def monitor(row):
    case = row["case"]
    out = score.monitor(dict(row, case="matched" if case == "off" else case), 6.)
    out.update({key: row[key] for key in ("n", "sign", "matched", "energy", "reserve", "flux")})
    if case != "strong" and not row["matched"]:
        out["valid"] = False
    return out


def history(root):
    out = {}
    for case in ("matched", "strong", "off"):
        runs = [[read(root, case, n, s)[0] for s in bg.SIGNS]
                for n in STEPS if n == min(STEPS) or case == "matched"]
        out[case] = [[monitor(r) for r in pair] for pair in runs]
        if case == "matched":
            out["continuation"] = [score.continuation(pair) for pair in zip(*runs)]
    out["valid"] = all(r["valid"] for c in ("matched", "strong", "off")
                       for pair in out[c] for r in pair) and all(
                           c and c["end"] == 6 for c in out["continuation"])
    return out


def crosscheck(root, other, sign):
    row, new = read(root, "matched", max(STEPS), sign)
    base = bg.key(other, "matched", 512, sign, 20)
    old = np.load(base.with_suffix(".npy"), mmap_mode="r")
    previous = json.loads(base.with_suffix(".json").read_text())
    common = score.continuation((previous, row))
    m = round(common["end"]*1000)+1
    diff = np.array(new[:m])
    diff[:, :, :512] -= old[:m]
    # Triangle inequality over the entire meridian, for the two interpolants.
    common["optical_l1"] = np.abs(diff).sum(axis=2).max(axis=0).tolist()
    return common


def trace(root, n, sign, rate=40):
    modes = read(root, "matched", n, sign, rate)[1]
    return fan.trace(modes, 1 if n == min(STEPS) else 2)


def decision(runs, controls, verify):
    result = score.compare(runs, False, 6., controls)
    if result["passed"] is not None and result["groups"]:
        checks = [verify(sign, result["q"], ray[0]) for sign, ray in zip(bg.SIGNS, result["example"])]
        result["direct"] = checks
        if any(abs(c[0]-r[1]) >= .0001 for c, r in zip(checks, result["example"])):
            result["passed"] = None
    if result["passed"] is not None:
        result["switches"] = [dict(q=q, rays=runs[:, :, i].tolist())
                              for g in result["groups"] for i, q in enumerate(fan.Q)
                              if g["start"] <= q <= g["end"]]
    result["any_switch"] = None if result["passed"] is None else bool(result["count"])
    return result


def controls_pass(difference, strong):
    return (0 <= difference < 1e-10 and len(strong) == 2
            and all(abs(x[0]-t) < .002 for x, t in zip(strong, (4.57479, 3.15708))))


def measure(root, other, workers):
    out = history(root)
    if not out["valid"]:
        return dict(out, any_switch=None, passed=None)
    out["cosine"] = [crosscheck(root, other, s) for s in bg.SIGNS]
    off = [read(root, "off", min(STEPS), s)[1] for s in bg.SIGNS]
    out["off_difference"] = float(np.max(abs(off[0]-off[1])))
    strong = [direct(read(root, "strong", min(STEPS), s)[1], .99448, .30, s)[0]
              for s in bg.SIGNS]
    out["positive"] = strong
    controls = controls_pass(out["off_difference"], strong)
    extra = root/"undamped"
    coarse = min(STEPS)
    check = [monitor(read(extra, "matched", coarse, s, 0)[0]) for s in bg.SIGNS]
    out["undamped"] = dict(monitors=check)
    with ProcessPoolExecutor(workers) as pool:
        tasks = [[pool.submit(trace, root, n, s) for s in bg.SIGNS] for n in STEPS]
        redo = ([pool.submit(trace, extra, coarse, s, 0) for s in bg.SIGNS]
                if all(r["valid"] for r in check) else [])
        runs = np.array([[job.result() for job in pair] for pair in tasks])
        if redo:
            second = np.array([job.result() for job in redo])
            delta = abs(second-runs[0])
            out["undamped"].update(maps=[score.summary(a, 6.) for a in second],
                                   changed_sides=(delta[:, :, 0] > 0).sum(axis=1).tolist(),
                                   time_difference=delta[:, :, 1].max(axis=1).tolist())
    np.save(root/"fan", runs)

    def verify(sign, q, side):
        row, path = direct(read(root, "matched", max(STEPS), sign)[1], q, .30, side)
        out.setdefault("paths", []).append(path)
        return row

    out.update(decision(runs, controls, verify))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--cached", action="store_true")
    args = parser.parse_args()
    root = args.root
    if not args.cached:
        root.mkdir(parents=True)
        generate(root, args.workers)
        repeat(root/"undamped", args.workers)
        bg.generate(root, args.workers, [("matched", 512, s, 20) for s in bg.SIGNS])
    result = measure(root, root, args.workers)
    (root/"results.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
