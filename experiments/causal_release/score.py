"""Check registration independently of the exploratory tilted surfaces."""
import json
from pathlib import Path

import numpy as np

from .run import PEAKS, SIZES

HERE = Path(__file__).parent


def archive():
    return [json.loads((HERE/f"p{p:.2f}.json").read_text()) for p in PEAKS]


def classify(record):
    value = record["minimum"]
    if value > .005:
        return "clear"
    if value < -.005:
        return "trapped"
    return "unresolved"


def validate(data):
    runs = data["runs"]
    if [r["n"] for r in runs] != list(SIZES):
        raise ValueError("grid sequence")
    for row in runs:
        a, b = row["near"]["initial"], row["late"]["initial"]
        if any(abs(a[k]-b[k]) > 1e-10 for k in ("area", "charge", "flux", "kinetic", "equator_radius")):
            raise ValueError("launches not matched")
        if not 0 < a["arrival"] == a["edge"] < b["arrival"]:
            raise ValueError("initial band")
        if not np.isclose(a["lapse"]*a["edge"], b["lapse"]*b["edge"], atol=1e-10, rtol=0.):
            raise ValueError("proper band width")
    for side in ("near", "late"):
        a, b, c = items = [r[side] for r in runs]
        for r in items:
            if r["end"] != 1.65 or not r["minimum"] <= r["eq_min"] <= r["final"]:
                raise ValueError("coverage or extrema")
            for k, low in (("zeros", "minimum"), ("eq_zeros", "eq_min")):
                if (bool(r[k]) != (r[low] < 0) or
                        min(np.diff([0., *r[k], r["end"]])) <= 0):
                    raise ValueError("zero list")
            if min(r["errors"].values()) < 0:
                raise ValueError("negative norm")
        if len({classify(r) for r in items}) != 1 or abs(b["minimum"]-c["minimum"]) >= .002:
            raise ValueError("minimum refinement")
        for k in ("zeros", "eq_zeros"):
            if len(b[k]) != len(c[k]) or c[k] and abs(b[k][0]-c[k][0]) >= .002:
                raise ValueError("zero refinement")
        for k in ("h", "momentum"):
            if not c["errors"][k] < b["errors"][k] < a["errors"][k]:
                raise ValueError("constraints")
        if max(c["errors"][k] for k in ("axis", "charge", "flux", "budget")) >= 1e-4:
            raise ValueError("conservation or regularity")
        if min(c["errors"][k] for k in ("excursion", "spread", "electric")) <= 0:
            raise ValueError("frozen degrees of freedom")
    if not 0 <= runs[-1]["before"] < 1e-4:
        raise ValueError("pre-contact discrepancy")
    return runs[-1]


def score(rows):
    json.dumps(rows, allow_nan=False)
    if [r["peak"] for r in rows] != list(PEAKS):
        raise ValueError("case sequence")
    splits, transport = [], False
    for row in rows:
        a = validate(row)
        late = a["late"]
        split = (classify(a["near"]) == "clear" and classify(late) == "trapped"
                 and late["eq_zeros"] and late["eq_zeros"][0] < late["initial"]["arrival"])
        if split:
            splits.append(row["peak"])
        if row["peak"] == 1.70 and split:
            c = a["comparison"]
            transport = (0 < c["contact"] < c["tau"] and
                         min(c["export"], c["relief"], c["retained"]) > 0)
    return dict(splits=splits, transport=transport)


if __name__ == "__main__":
    print(score(archive()))
