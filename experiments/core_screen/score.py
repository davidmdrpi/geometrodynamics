"""Replay the registered decisions, keeping angular and zero searches separate."""
import json

import numpy as np

from .boundary import NAMES
from .gravity import HERE, FLOOR, LABELS, LIMIT, cases
from .sigma import CUTS


def check(value, label):
    if not value:
        raise ValueError(label)


def read(root=HERE):
    return {k: json.loads((root/f"{k}.json").read_text()) for k in ("gravity", "boundary", "sigma")}


def gravity(data):
    scores = []
    inputs = list(cases())
    for key in ("gravity", "boundary"):
        search = key == "boundary"
        expected = [(d, a) for d, a in inputs if a or not search]
        for (d, a), row in zip(expected, data[key], strict=True):
            check((row["grid"], row["alpha"]) == (d["grid"], a), "case")
            if not search:
                check(row["length"] == float(d["T"])*float(d["positions"][0][0]), "units")
            base, fine = row["base"], row["fine"]
            for z in (base, fine):
                check(0 < z["radius"] <= 1 and 0 < z["clock"] <= LIMIT, "geometry")
                if search:
                    f = z["factors"]
                    check(len(f) == len(NAMES) and abs(min(f)) < 1e-7
                          and z["event"] == NAMES[np.argmin(f)] and z["error"] < 1e-6,
                          "boundary")
                    continue
                f = np.array(z["last_factors"])
                low = np.array(z["min_factors"])
                check(f.shape == low.shape == (7,) and np.all(low <= f)
                      and min(low) >= FLOOR-1e-7 and 0 <= z["max_error"] < 1e-6,
                      "safety")
                check(np.allclose(f[4:]/f[1:4], z["last_c2"])
                      and np.all(np.array(z["min_c2"]) <= z["last_c2"])
                      and np.all(np.array(z["max_c2"]) >= z["last_c2"])
                      and abs(z["strength"]-abs(a)*np.sqrt(z["curvature"])) < 1e-9,
                      "speeds")
                if z["stop"] == "volume":
                    check(abs(z["clock"]-LIMIT) < 1e-8, "volume")
                elif z["stop"] == "turn":
                    check(abs(z["rate"]) < 1e-8, "rate")
                else:
                    check(abs(min(f)-FLOOR) < 1e-7 and z["stop"] == LABELS[f.argmin()]
                          and z["rate"] < 0, "stop")
                if not a:
                    check(z["stop"] == "volume" and z["min_c2"] == z["max_c2"] == [1.]*3,
                          "Einstein control")
            field = "event" if search else "stop"
            check(base[field] == fine[field] and abs(base["radius"]/fine["radius"]-1) < 1e-4,
                  "refinement")
            if a and not search:
                scores.append(fine["stop"] in LABELS)
    return all(scores)


def sigma(records):
    archive = json.loads((HERE.parent/"turnaround/results.json").read_text())["currents"]
    ref = {a["n"]: a["measures"][-1]["windows"][1]["canonical"][0][-1] for a in archive}
    answers = []
    for n, group in zip((96, 128), (records[:4], records[4:]), strict=True):
        check([(r["n"], r["cells"]) for r in group] ==
              [(n-16, 400), (n, 200), (n, 400), (n, 800)], "sigma coverage")
        for run in group:
            rows = run["rows"]
            check([(r["x"], r["width"]) for r in rows] == list(CUTS), "cuts")
            check(abs(rows[-1]["actual"]/ref[run["n"]]-1) < 1e-6, "parent flux")
            for r in rows:
                check(0 <= r["early"] < 1e-5*r["peak"] and
                      all(len(r[k]) == 3 and r[k][2] == 0 for k in ("excess", "quadratic")),
                      "causal or null control")
        values = np.array([[[r["actual"], *r["excess"][:2], *r["quadratic"][:2]]
                            for r in run["rows"]] for run in group])
        last = values[-1]
        spread = np.max(abs(values-last), axis=0)
        ratio = values[:, -1, 1]/values[:, -1, 0]
        error = max(abs(ratio-ratio[-1]))
        check(error < .01 and last[-1, 0] > 0, "sigma refinement")
        gap = .5-ratio[-1]
        answers.append(dict(n=n, retained=1-ratio[-1], refinement=error,
                            S1=None if abs(gap) <= error else bool(gap > 0),
                            signs=np.where(abs(last[:, 1:]) > spread[:, 1:],
                                           np.sign(last[:, 1:]), 0).astype(int).tolist()))
    return answers


def score(data):
    json.dumps(data, allow_nan=False)
    return dict(G1=gravity(data), sigma=sigma(data["sigma"]))


if __name__ == "__main__":
    print(json.dumps(score(read()), indent=2))
