"""Grid cells inside the characteristic disk of docs/vortex_characteristic.md, from the #436 archive.

The disk has conformal radius 3T with T = exp(w - w_in + 3(r - r_in))/|r_t,in|, normalized at b/16.
Reads saved runs only. A resolved disk does not make the estimate apply there: it also assumes that
the transverse scale already contracts, which happens only below about 1e-5 b.
"""

import csv
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger.vortex_focus_probe import CONFIG

RUNS = Path(__file__).parent/"runs"
FOCUS = RUNS/"20261226_vortex_focus_probe"


def cells(name="fine_96"):
    """Map each crossing radius R/b to (cells across the disk radius, transverse rate over inward rate)."""
    lapse = json.loads((RUNS/"20261226_vortex_bounds_probe/probe.json").read_text())["axis"]["lapse"]
    run = next(r for r in json.loads((FOCUS/"probe.json").read_text())["runs"] if r["file"] == name+".csv")
    with (FOCUS/run["file"]).open() as f:
        levels = [int(row["level"]) for row in csv.DictReader(f)]
    events = run["events"]
    start = next(e for e in events if e["radius"] < .07)
    spacing = CONFIG[run["variant"].partition("_")[0]][0]
    out = {}
    for e in events:
        T = np.exp(e["w"]-start["w"])*(e["radius"]/start["radius"])**3/-start["rt"]
        out[e["radius"]] = float(3*T*lapse/(spacing/2**levels[e["index"]])), -e["a"]
    return out


if __name__ == "__main__":
    for name in ("coarse_80", "fine_96", "coarse_112", "fine_128"):
        print(name)
        for radius, (count, rate) in list(cells(name).items())[:5]:
            print(f"  R/b = {radius:<5.3g} {count:6.2f} cells, transverse rate / inward rate {rate:+.3f}")
