"""Replay registered decisions and the subsequent auxiliary focusing bound."""
import argparse
import json
from pathlib import Path

import numpy as np

from .run import HERE, FLOORS, LIMIT, TURNS, cases


def require(condition, message):
    if not condition:
        raise ValueError(message)


def horizon(s, plane, eps, length):
    """Upper bounds to the end of regular homogeneous q evolution, from this slice."""
    if min(s, plane, eps, length) <= 0:
        raise ValueError("positive branch")
    k = s*np.sqrt(eps)
    c = 37/120-11/(3*k*k)
    require(c > 0, "insufficient contraction")
    return dict(contraction=k, lifetime=np.arctanh(np.sqrt(5)/k)*np.sqrt(eps/5),
                distance=length/(s*plane*c))


def check_event(e, eps):
    d = np.array(e["d"])
    require(d.shape == (3,) and min(d) > 0 and e["hessian"] > 0, "deformation")
    require(min(e["plane"], e["radius"], e["q_plane"], e["contraction"],
                e["kinetic"], e["gradient"], e["det_rate"]) > 0, "positivity")
    require(np.allclose(e["gravity"], np.sqrt(d[1:]/d[0]), atol=1e-13, rtol=1e-11)
            and len(e["waves"]) == 8 and np.all(np.diff(e["waves"]) >= 0)
            and e["waves"][3] < 0 < e["waves"][4], "characteristics")
    h, j, area, _ = e["rates"]
    require(np.isclose(h+3*j, area) and 0 <= e["error"] < 1e-6, "field equations")
    require(e["curvature"] >= 4*h**4 and e["auxiliary"] >= 4*(e["contraction"]/5)**4,
            "curvature")
    if eps > 0:
        require(0 <= e["graviton"] <= e["light"], "cone order")


def validate(r, eps):
    stops = r["stops"]
    require(len(stops) == (3 if eps else 1), "floor coverage")
    require(0 <= r["max_error"] < 1e-6 and
            min(r["min_gradient"], r["min_kinetic"], r["min_rate_det"]) > 0, "history")
    require(r["initial"]["elapsed"] == r["initial"]["light"] == r["initial"]["graviton"] == 0, "initial time")
    for e in [r["initial"], *stops, *r["turns"]]:
        check_event(e, eps)
        require(e["error"] <= r["max_error"] and max(e["gravity"]) <= r["max_gravity"]
                and e["rates"][3] <= r["max_area_rate"], "extrema")
    for before, e, floor in zip([r["initial"]]+stops[:-1], stops, FLOORS[:len(stops)], strict=True):
        require(all(e[k] > before[k] for k in ("elapsed", "light", "graviton")), "clocks")
        if not eps:
            require(e["cause"] == "volume" and np.isclose(e["clock"], LIMIT)
                    and e["gravity"] == [1., 1.] and np.isclose(e["curvature"], e["auxiliary"]),
                    "Einstein limit")
        else:
            values = dict(zip(("density", "plane", "sphere", "hessian"),
                              [*e["d"], e["hessian"]], strict=True))
            require(abs(min(values.values())-floor) < 1e-10
                    and abs(values[e["cause"]]-floor) < 1e-10, "stop")
    for e in r["turns"]:
        require(abs(e["rates"][TURNS.index(e["field"])]) < 1e-6
                and 0 < e["clock"] < stops[-1]["clock"], "turn")


def score(rows):
    json.dumps(rows, allow_nan=False)
    gaps, positives, negatives, turns, outcomes, bounds = [], [], [], [], [], []
    for row, (entry, eps) in zip(rows, cases(), strict=True):
        length = float(entry["positions"][0][0])*float(entry["T"])
        require((row["grid"], row["eps"], row["length"]) == (entry["grid"], eps, length),
                "entry")
        base, fine = row["base"], row["fine"]
        for run in (base, fine):
            validate(run, eps)
            v = [float(x[0]) for x in entry["velocities"][1:3]]
            require(np.allclose(run["initial"]["rates"][:2], v), "physical rates")
        for key, labels in (("turns", ("field", "minimum")), ("stops", ("cause",))):
            for a, b in zip(base[key], fine[key], strict=True):
                require(all(a[k] == b[k] for k in labels), "stop type")
                gaps.append(abs(a["radius"]/b["radius"]-1))
        if not eps:
            continue
        primary = fine["stops"][0]
        sphere = [t for t in fine["turns"] if t["field"] == "sphere" and t["minimum"]
                  and t["clock"] <= primary["clock"]]
        # P1 tests a necessary combination on the registered interval.
        outcomes.append(not sphere or fine["max_area_rate"] < 0)
        if eps < 0:
            negatives.append(primary["cause"] == "hessian" and primary["d"][0] > .1)
        else:
            positives.append(fine["primary_min_gravity"] < .5)
            turns.extend(t["rates"][3] < 0 for t in sphere)
            for t in [*sphere, primary]:
                bound = horizon(t["contraction"], t["q_plane"], eps, length)
                end = fine["stops"][-1]
                require(end["graviton"]-t["graviton"] < bound["distance"], "reach")
                bounds.append(dict(grid=row["grid"], eps=eps, start=t.get("field", "primary"),
                                   **bound, total=t["graviton"]+bound["distance"],
                                   measured_gravity=end["graviton"]-t["graviton"],
                                   measured_light=end["light"]-t["light"]))
    require(max(gaps) < 1e-4, "radius refinement")
    return dict(P1=all(outcomes), P2=all(negatives), P3=all(positives), P4=any(turns),
                max_radius_gap=max(gaps), bounds=bounds)


def read():
    return json.loads((HERE/"results.json").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path)
    parser.add_argument("--out", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    data = ([json.loads((args.root/f"run{i}.json").read_text()) for i, _ in enumerate(cases())]
            if args.root else read())
    print(json.dumps(score(data), indent=2))
    if args.root:
        args.out.write_text(json.dumps(data, allow_nan=False, indent=1)+"\n")
