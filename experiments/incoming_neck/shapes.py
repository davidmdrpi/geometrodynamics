"""Exploratory extension of the #449 static shape scan to the second space."""
import json
from pathlib import Path

from experiments.closure_ledger.vortex_shapes_probe import (
    MIRRORS, REACH, WAYS, allowed, closed_shapes, pair, solve,
)

from .exchange import CASES


def scan():
    flux, part, _ = CASES[1]
    p = solve(.1, flux, 3., part)
    least = .001
    rows = []
    for k in range(9):
        for m in range(5):
            for mirror in MIRRORS:
                row = dict(k=k, m=m, mirror=mirror,
                           allowed=[allowed(k, m, mirror, turn) for turn in (False, True)])
                for way, args in WAYS.items():
                    data = closed_shapes.growing(p, k, m, mirror, least=least, reach=REACH, **args)
                    row[way] = dict(grow=[[j, *pair(q)] for j, q in data['shapes']],
                                    false=data['false'], unmatched=data['unmatched'])
                rows.append(row)
    return dict(flux=flux, part=part, W_E=p['circle'], errors=p['solution'].errors(),
                least=least, reach=REACH, ways=WAYS, rows=rows)


def archive(data):
    """Keep each harmonic sector on its own line."""
    header = json.dumps({k: v for k, v in data.items() if k != 'rows'}, indent=2, allow_nan=False)
    lines = [json.dumps(row, allow_nan=False) for row in data['rows']]
    return header[:-2]+',\n  "rows": [\n    '+',\n    '.join(lines)+'\n  ]\n}\n'


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(archive(scan()))
