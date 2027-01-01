"""Replay the predeclared numerical gates and the exploratory fold asymptote."""
import json
from math import isclose

import numpy as np

from geometrodynamics.bulk.auxiliary_focusing import Sheet, stiff_wall_determinant
from .run import HERE, TARGET, cases, read


def archive():
    return json.loads((HERE/"results.json").read_text())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def score(rows):
    json.dumps(rows, allow_nan=False)
    previous = read()
    inputs = [(i, d, e) for i, (d, e) in enumerate(cases()) if e >= 0]
    changes, comparisons, deviations, budgets = [], [], [], []
    for (i, entry, eps), row in zip(inputs, rows, strict=True):
        require((i, entry["grid"], eps) == (row["index"], row["grid"], row["eps"]), "input")
        old = previous[i]["fine"]
        length = float(entry["positions"][0][0])*float(entry["T"])
        mag = 2*length*abs(float(entry["positions"][4][0]))
        start = old["initial"]
        sheet = Sheet(length, mag, -start["rates"][3]/start["q_plane"])
        time, _, distance, _ = sheet.budgets()
        require(isclose(time, row["time"]) and isclose(distance, row["distance"])
                and isclose(distance/TARGET, row["threshold"]), "entry budget")
        if eps == 0:
            continue
        for r in (row["base"], row["fine"]):
            require(0 <= r["max_error"] < 1e-5 and 0 <= r["max_drift"] < 1e-6
                    and r["min_growth"] >= -1e-9, "constraints")
            end = r["end"]
            for event in [*r["turns"], r["primary"], end]:
                require(min(event[k] for k in ("d", "radius", "ratio", "plane", "inward",
                                              "elapsed", "light", "gravity")) > 0, "regularity")
                require(abs(stiff_wall_determinant(event["d"], event["ratio"])
                            -event["limit_det"]) < 1e-12, "limiting model")
                require(event["pressure_error"] < 1e-6 and event["hamiltonian"] < 1e-5,
                        "event residual")
            require(abs(end["det"]) < 1e-8 and end["forcing"] < 0, "velocity fold")
            require(all(abs(t["forcing"]) < 1e-7 for t in r["turns"]), "turn condition")
            timeline = [0., *[t["clock"] for t in r["turns"]], end["clock"]]
            require(min(np.diff(timeline)) > 0, "event order")
            require(abs(r["primary"]["d"]-.01) < 1e-10, "pressure stop")
            for key, prior in (("radius", "radius"), ("elapsed", "elapsed"),
                               ("gravity", "graviton"), ("light", "light")):
                comparisons.append(abs(r["primary"][key]/old["stops"][0][prior]-1))
            fractions = np.array(end["integrals"])/sheet.budgets(end["inward"])
            require(len(fractions) == 4 and min(fractions) > 0 and max(fractions) <= 1
                    and np.allclose(fractions, r["fractions"], atol=0., rtol=1e-8)
                    and isclose(fractions[0], fractions[1])
                    and isclose(fractions[2], fractions[3]), "integrals")
            budgets.append(max(fractions))
            law = r["law"]
            require(law["slope"] < 0 < law["beta"] and law["coefficient"] > 0, "simple fold")
            errors = []
            for h, sample in zip((.01, .001, .0001), law["checks"], strict=True):
                require(h == sample["gap"] and sample["remaining"] > 0, "sample")
                errors.append(abs(sample["scaled"]/law["coefficient"]-1))
            require(errors[0] > errors[1] > errors[2] and errors[2] < .001, "asymptote")
            deviations.append(errors[2])
        for a, b in zip([row["base"]["end"], *row["base"]["turns"]],
                        [row["fine"]["end"], *row["fine"]["turns"]], strict=True):
            for key in ("radius", "light", "gravity", "elapsed", "ratio"):
                changes.append(abs(a[key]/b[key]-1))
    require(max(changes) < .001 and max(comparisons) < .001, "refinement")
    return dict(refinement=max(changes), primary=max(comparisons),
                closest_law_error=max(deviations), largest_budget_fraction=max(budgets))


if __name__ == "__main__":
    print(json.dumps(score(archive()), indent=2))
