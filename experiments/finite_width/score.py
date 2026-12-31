"""Score the registered contrasts only after checking both grids and controls."""
import argparse
import json
from pathlib import Path
from math import isfinite

from experiments.neck_transmission.background import WEAK
from .experiment import CASES, GRIDS, pulses

KEYS = ("T", "R", "E", "W")


def valid_wave(record):
    t, r, e, w = (record[k] for k in KEYS)
    i, b, s = (record[k] for k in ("incoming", "peak", "S"))
    return (s is not None and all(map(isfinite, [i, t, r, e, w, b, s]))
            and min(t, r, e) >= 0 and abs(i-1) < 1e-8 and 0 <= b < 5e-5
            and abs(t+r+e-i-w) <= b+1e-12 and t+r > 0 and abs(s-t/(t+r)) < 1e-12)


def valid_launch(name, meta):
    x, sign = CASES[name]
    if not x:
        return meta.get("static") is True
    return (meta["X"] == x and meta["sign"] == sign and meta["matched"] is True
            and 0 < meta["reserve"] <= 1 and 0 <= meta["flux"] < 1e-10
            and abs(meta["energy"]/(x*WEAK)-1) < 1e-8 and len(meta["errors"]) == 3
            and all(0 <= e < 1e-6 for e in meta["errors"]))


def check(name, case):
    if name != case["case"] or not 0 <= case["log_difference"] < .001:
        raise ValueError("background mismatch")
    setups = pulses()
    for grid, (n, cells, steps) in zip(("coarse", "fine"), GRIDS):
        row = case[grid]
        m = row["background"]
        if (m["n"], row["cells"], row["substeps"]) != (n, cells, steps):
            raise ValueError("wrong grid")
        if not valid_launch(name, m):
            raise ValueError("invalid launch or evolution")
        for p, r in zip(setups, row["waves"], strict=True):
            if ((p.ell, p.duration) != (r["ell"], r["duration"])
                    or not abs(r["load"]-p.load) < 1e-10):
                raise ValueError("wrong pulse")
    if name == "static":
        f = case["free"]
        if (not valid_wave(f) or abs(f["T"]-1) > 1e-6 or f["W"] != 0
                or any(r["W"] != 0 for g in ("coarse", "fine") for r in case[g]["waves"])):
            raise ValueError("failed free or static work control")
    return [valid_wave(a) and valid_wave(b) and max(abs(a[k]-b[k]) for k in KEYS) < .0002
            for a, b in zip(case["coarse"]["waves"], case["fine"]["waves"], strict=True)]


def contrast(plus, minus, raised):
    dt, ds, de = ([a[k]-b[k] for a, b in zip(left, right, strict=True)]
                  for k, left, right in (("T", plus, minus), ("S", plus, minus),
                                         ("T", raised, plus)))
    gap = [abs(b)-abs(a) for a, b in zip(dt, de)]
    residual = plus[1]["peak"]+minus[1]["peak"]
    margin = max(5*abs(dt[1]-dt[0]), 5*residual)
    width = (abs(dt[1]) < .01 if abs(abs(dt[1])-.01) > margin else None)
    resolved = (abs(dt[1]) > max(1e-5, margin)
                and abs(ds[1]) > max(1e-5, 5*abs(ds[1]-ds[0])) and dt[1]*ds[1] > 0)
    tolerance = max(1e-5, 5*abs(gap[1]-gap[0]), 5*(residual+raised[1]["peak"]))
    ordering = gap[1] > 0 if abs(gap[1]) > tolerance else None
    return dict(phase_T=dt, phase_share=ds, extra_T=de, margin=margin, small=width,
                resolved=resolved, gap=gap, gap_margin=tolerance, extra_larger=ordering)


def summarize(data):
    gates = {name: check(name, data[name]) for name in CASES}
    scores = []
    for j in range(len(pulses())):
        def rows(name):
            return [data[name][g]["waves"][j] for g in ("coarse", "fine")]
        if not all(gates[k][j] for k in ("static", "plus", "minus")):
            scores.append(None)
            continue
        a = contrast(rows("plus"), rows("minus"), rows("raised") if gates["raised"][j]
                     else rows("plus"))
        if not gates["raised"][j]:
            for key in ("extra_T", "gap", "gap_margin", "extra_larger"):
                a[key] = None
        scores.append(a)
    small = [r["small"] if r else None for r in scores[:3]]
    seen = [r["resolved"] if r else None for r in scores[:3]]
    return dict(gates=gates, comparisons=scores,
                P1=False if False in small else (None if None in small else True),
                P2=True if True in seen else (None if None in seen else False),
                P3=scores[2]["extra_larger"] if scores[2] else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    data = {k: json.loads((root/f"{k}.json").read_text()) for k in CASES}
    print(json.dumps(summarize(data), indent=2, allow_nan=False))
