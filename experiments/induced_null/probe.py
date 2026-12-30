"""Replay and rescore the registered tests. Usage in docs/induced_null.md."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from . import check, incoming, loaded

HERE = Path(__file__).parent
REFINED = ((56, .06), (64, .05))
EXTRA = ("K4", "K5")


def jobs():
    first = [("incoming", k, n, steps) for k in incoming.CASES for n, steps in incoming.GRIDS]
    second = [("loaded", k, n, dt) for k in loaded.NAMES
              for n, dt in loaded.GRIDS+(REFINED if k in EXTRA else ())]
    return first+second


def run(job):
    kind, name, n, step = job
    return (incoming if kind == "incoming" else loaded).run(name, n, step)


def finite(x, length):
    z = np.asarray(x, dtype=float)
    if z.shape != (length,) or not np.isfinite(z).all():
        raise ValueError("missing or nonfinite data")
    return z


def screen(rows):
    """Validate all sign and grid records before comparing the incoming traces."""
    grids = [n for n, _ in incoming.GRIDS]
    limits = [1e-7, 1e-7, 1e-7, 1e-5]
    arrays = {}
    errors = []
    target = rows["magnetic+", grids[1]]["energy"]
    if not np.isfinite(target) or target <= 0:
        raise ValueError("missing reference energy")
    for k in incoming.CASES:
        for n, steps in incoming.GRIDS:
            row = rows[k, n]
            err = finite(row["errors"], 4)
            if (row["steps"] != steps or not (0 <= row["flux_error"] < 1e-10)
                    or not np.all((0 <= err) & (err < limits))):
                errors.append([k, n])
            if k.startswith("pair") and not (row["maximum"] >= .001-1e-12 and np.any(row["tensor"])):
                raise ValueError("missing tensor evolution")
            if not (0 < row["inward"] <= row["energy"] and abs(row["energy"]/target-1) < 1e-8):
                errors.append([k, n])
            for key in ("C", "H", "E", "tensor"):
                arrays[k, n, key] = finite(row[key], len(incoming.FIRST))
            if not np.allclose(arrays[k, n, "C"], arrays[k, n, "H"]/2-2*arrays[k, n, "E"]/3,
                               rtol=0, atol=1e-11):
                raise ValueError("inconsistent projections")
    if errors:
        return {"unresolved": errors}

    def trace(k, key="C"):
        return np.stack([arrays[k, n, key] for n in grids])

    def split(prefix, key="C"):
        return (trace(prefix+"+", key)-trace(prefix+"-", key))[:, 30:]

    def peak(z):
        return float(np.max(abs(z)))

    hmin = min(float(trace(k, "H").min()) for k in incoming.CASES)
    d = split("pair")
    i = int(np.argmax(abs(d[1])))
    contrast, error = peak(d[1]), peak(d[1]-d[0])
    signal = contrast > max(1e-9, 10*error)
    counts = [(trace(k)[:, 30:] < 0).sum(axis=1) for k in ("pair+", "pair-")]
    gap = counts[0]-counts[1]
    duration = abs(gap[1]) >= 5 and abs(gap[1]) > 5*abs(gap[1]-gap[0])
    peaks = {}
    for k in ("pair+", "pair-", "scalar", "electric"):
        v = trace(k)
        peaks[k] = np.max(abs(v[:, 30:]-v[:, :1]), axis=1)

    def enhanced(k):
        three = (peaks[k], peaks["scalar"], peaks["electric"])
        margin = max(1e-9, 10*max(abs(z[1]-z[0]) for z in three))
        return three[0][1] > max(three[1][1], three[2][1])+margin

    zero = peak(split("free"))
    shaped = [d[:, i]+eps*split("pair", "tensor")[:, i] for eps in (-.001, .001)]
    size = max(finite([rows[k, n]["maximum"] for k in ("pair+", "pair-") for n in grids], 4))
    robust = signal and 0 < size < .05 and all(
        z[1]*d[1, i] > 0 and abs(z[1]) > max(contrast/2, 10*abs(z[1]-z[0])) for z in shaped)
    return dict(P1=hmin >= -1e-7, P2=bool(duration), P3=any(enhanced(k) for k in ("pair+", "pair-")),
                P4=signal and zero < 1e-10, P6=bool(robust), H_min=hmin,
                negative_samples=[x.tolist() for x in counts], peaks={k: x.tolist() for k, x in peaks.items()},
                phase_peak=contrast, phase_error=error, free=zero, at=float(incoming.FIRST[i+30]),
                split={key: float(split("pair", key)[1, i]) for key in ("C", "H", "E")},
                controls={k: peak(split(k)[1]) for k in ("magnetic", "metric")},
                tensor=[z.tolist() for z in shaped], maximum=float(size))


def transfer(rows, name, grids):
    gaps, errors = [], []
    for n, dt in grids:
        row = rows[name, n]
        if len(row["phases"]) != 2 or not 0 < row["dt"] <= dt*(1+1e-12):
            raise ValueError("invalid loaded record")
        err = finite(row["errors"], 4)
        if not np.all((0 <= err[:3]) & (err[:3] < [1e-5, 1e-4, 1e-4])):
            errors.append(n)

        def metrics(p):
            c, r = (finite(p[key], len(loaded.CLOCK)) for key in ("C", "log_radius"))
            values = np.array([-simpson(c[:51], x=loaded.CLOCK[:51]),
                               4*simpson(r[:51], x=loaded.CLOCK[:51]),
                               4*simpson(r[150:], x=loaded.CLOCK[150:])])
            if not np.allclose(values, [p["early"], p["control"], p["later"]], rtol=0., atol=1e-12):
                raise ValueError("loaded integrals disagree with traces")
            return values

        gaps.append(metrics(row["phases"][0])-metrics(row["phases"][1]))
    fine = gaps[1]
    change = abs(fine-gaps[0])
    resolved = (abs(fine) > np.maximum(1e-9, 5*change)) & (not errors)
    return dict(failed_grids=errors, gaps=fine.tolist(), changes=change.tolist(),
                agrees=bool(fine[0]*fine[2] > 0) if resolved[0] and resolved[2] else None,
                control=bool(fine[1]*fine[2] > 0) if resolved[1] and resolved[2] else None)


def judge(records):
    """Reject incomplete archives. Score the original grids and show refinements separately."""
    rows = {(r["name"], r["n"]): r for r in records}
    if len(rows) != len(records) or set(rows) != {(k, n) for _, k, n, _ in jobs()}:
        raise ValueError("missing, duplicate or unexpected run")
    original = {k: transfer(rows, k, loaded.GRIDS) for k in loaded.NAMES}
    extra = {k: transfer(rows, k, REFINED) for k in EXTRA}
    answers = [x["agrees"] for x in original.values()]
    return dict(incoming=screen(rows), original=original, refinement=extra,
                P5=False if False in answers else None if None in answers else True)


def save(records, checks, directory):
    result = judge(records)
    directory.mkdir(exist_ok=True, parents=True)
    for name, value in (("results", result), ("checks", checks)):
        (directory/(name+".json")).write_text(json.dumps(value, allow_nan=False, indent=2)+"\n")
    with (directory/"traces.jsonl").open("w") as stream:
        for row in records:
            print(json.dumps(row, allow_nan=False, separators=(",", ":")), file=stream)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="run again and write a new archive here")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.output is None:
        result = judge([json.loads(line) for line in (HERE/"traces.jsonl").read_text().splitlines()])
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            records = list(pool.map(run, jobs()))
        result = save(records, dict(witness=[check.witness(n) for n in (24, 48)], static=check.static()), args.output)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
