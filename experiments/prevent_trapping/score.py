"""Score the predeclared comparison separately from the exploratory barriers."""
import json
from pathlib import Path

from .run import cases


def archive():
    return json.loads(Path(__file__).with_name("results.json").read_text())


def classify(row):
    if row["minimum"] < -.005:
        return "trapped"
    if row["end"] != 1.65:
        raise ValueError("truncated before decision")
    return "clear" if row["minimum"] > .005 else "unresolved"


def score(rows):
    json.dumps(rows, allow_nan=False)
    labels = []
    for launch, data in zip(cases(), rows, strict=True):
        if (data["mean"], data["amplitude"]) != (launch.mean, launch.amplitude):
            raise ValueError("unmatched placements")
        runs = data["runs"]
        coarse, mid, fine = runs
        for n, row in zip((128, 256, 512), runs, strict=True):
            if row["n"] != n or not 0 < row["end"] <= 1.65 or not 0 < row["slice_margin"] <= row["margin"]+1e-12:
                raise ValueError("grid or metric")
            if not row["minimum"] <= row["min_equator"] <= launch.expansion+1e-12:
                raise ValueError("inconsistent expansions")
            first = row["first"]
            if ((first is None) != (row["minimum"] > 0)
                    or first is not None and not 0 < first <= row["end"]):
                raise ValueError("first zero")
            if min(row[k] for k in ("budget", "drift", "axis", "h", "momentum")) < 0:
                raise ValueError("negative norm")
            if classify(row) != classify(fine):
                raise ValueError("classification changed")
        for key in ("h", "momentum", "axis"):
            if not fine[key] < mid[key] < coarse[key] or fine[key] >= 1e-4:
                raise ValueError("constraints")
        if max(fine["budget"], fine["drift"]) >= 1e-4:
            raise ValueError("transport")
        for k in ("first", "minimum"):
            if fine[k] is None and mid[k] is None:
                continue
            if mid[k] is None or fine[k] is None:
                raise ValueError("zero not reproduced")
            if k == "minimum" and fine["first"] is not None:
                continue  # different stop samples after the first zero
            if abs(mid[k]-fine[k]) >= .002:
                raise ValueError("refinement")
        labels.append(classify(fine))
    pairs = list(zip(labels[::2], labels[1::2], strict=True))
    return dict(pairs=pairs, splits=pairs.count(("trapped", "clear")))


if __name__ == "__main__":
    print(score(archive()))
