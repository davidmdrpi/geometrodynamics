"""Replay the registered tests from compact event and energy records."""
import argparse
import json
from pathlib import Path

import numpy as np

from experiments.vortex_visibility.run import emission_history, retarded, HERE as PREVIOUS
from .cones import HERE, DISTANCES
from .flux import CUTS
from .history import opening, GRIDS, turn_time, K

END = 1.74846596592087
RUNS = [(n, k) for n in GRIDS for k in (["base"] if n in (80, 112) else ["fine", "wide"])]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def near(x, y):
    return np.allclose(x, y, atol=1e-12, rtol=1e-11)


def decision(value, uncertainty):
    return None if abs(value) <= uncertainty else bool(value > 0)


def validate_cones(runs, deep):
    require([(r["n"], r["variant"]) for r in runs] == RUNS, "cone coverage")
    targets = [END] if deep else [*DISTANCES, END]
    powers = range(0, 13 if deep else 7, 2)
    old = json.loads((PREVIOUS/"results.json").read_text())["runs"]
    for r, parent in zip(runs, old, strict=True):
        h = emission_history(r["n"])
        require(opening.accurate(r["incoming"]) and len(r["incoming"]) == 6
                and near(r["turn"], turn_time(r["n"], r["period"]))
                and abs(r["period"]-parent["period"]) < 1e-8
                and abs(r["start"]-parent["start"]) < .0002, "parent")
        rows = r["rows"]
        require(len(rows) == len(targets)*len(powers), "event count")
        for j, x in enumerate(targets):
            events = rows[j::len(targets)]
            first = events[0]
            area = first["R"]**3*first["W"]
            require(first["dt"] == first["proper"] == 0, "clock origin")
            for key in ("dt", "proper"):
                require(np.all(np.diff([e[key] for e in events]) > 0), "clock order")
            for power, e in zip(powers, events, strict=True):
                require(e["power"] == power and near(e["x"], x)
                        and min(e["W"], e["R"], e["lapse"]) > 0
                        and abs(e["W"]*e["R"]**3*10**power/area-1) < 1e-8
                        and abs(e["rates"][1]+3*e["rates"][2]+1) < 1e-9, "area clock")
                require(e["min_speed"] >= 1 and len(e["max_errors"]) == 3
                        and all(0 <= v < .0001 for v in e["max_errors"]), "patch validity")
                te = r["start"]+e["dt"]-x
                require(near(te-r["turn"], e["lag"]), "retarded lag")
                source = retarded(h, te/r["period"], e["lapse"])
                require(all(near(e[k], v) for k, v in source.items()), "emission")
            if x == END:
                require(abs(events[1]["dt"]-parent["rows"][-1]["eta"]) < .002,
                        "equatorial replay")
    gaps = {}
    for key, bound in (("arrival", .002), ("radius", .01), ("curvature", .05), ("shift", .05)):
        changes = []
        for i in (1, 4):
            b = runs[i]
            for a in (runs[i-1], runs[i+1]):
                for u, v in zip(a["rows"], b["rows"], strict=True):
                    diff = (a["start"]+u["dt"]-b["start"]-v["dt"] if key == "arrival"
                            else u[key]/v[key]-1)
                    changes.append(abs(diff))
        gaps[key] = max(changes)
        require(gaps[key] < bound, "map refinement")
    return gaps


def map_tests(runs):
    results = []
    for trio in (runs[:3], runs[3:]):
        decisions = []
        for j, key, threshold, sign in ((4, "lag", 0., 1), (6, "lag", 0., -1), (9, "shift", 1., -1)):
            values = np.array([r["rows"][-10+j][key] for r in trio])
            delta = abs(values-values[1]).max()
            decisions.append(decision(sign*(values[1]-threshold), max(5*delta, .002)))
        results.append(dict(turn_at_half=decisions[0], opening_at_six=decisions[1],
                            redshift=decisions[2]))
    return results


def ledger(r):
    require(r["out"] >= 0 and r["inward"] >= 0 and min(r["initial"], r["final"]) >= 0
            and near(r["net"], r["out"]-r["inward"])
            and near(r["net"], r["scalar"]+r["dual"]), "current signs")
    return abs(r["final"]-r["initial"]+r["net"]-r["work"])


def transport_tests(records):
    require([d["n"] for d in records] == list(GRIDS), "transport coverage")
    for d in records:
        require(opening.accurate(d["incoming"]) and len(d["incoming"]) == 6
                and [m["order"] for m in d["measures"]] == [20, 40], "flux parent")
        for m in d["measures"]:
            require(m["energy"] > 0 and len(m["windows"]) == 2, "normalization")
            for window in m["windows"]:
                require([r["x"] for r in window] == CUTS, "cuts")
                require(all(ledger(r) < .0001 for r in window), "energy balance")
            for u, v in zip(*m["windows"], strict=True):
                require(near(u["final"], v["initial"]), "shared null slice")
    results = []
    for pair in (records[:2], records[2:]):
        estimates = [m for d in pair for m in d["measures"]]
        norm = max(abs(m["energy"]/estimates[-1]["energy"]-1) for m in estimates)
        net = np.array([[[r["net"] for r in w] for w in m["windows"]] for m in estimates])
        gap = abs(net-net[-1]).max()
        require(norm < .005 and gap < .0005, "flux refinement")
        errors = [ledger(w[-1]) for w in estimates[-1]["windows"]]
        limits, verdicts = [], []
        for value, noise in ((.01-net[:, 1, -1], errors[1]),
                             (net[:, 1, -1]-net[:, 0, -1], sum(errors))):
            limit = max(.00002, 5*abs(value-value[-1]).max(), 5*noise)
            limits.append(limit)
            verdicts.append(decision(value[-1], limit))
        results.append(dict(norm_gap=norm, net_gap=float(gap), limits=limits,
                            below_one_percent=verdicts[0], increased=verdicts[1]))
    return results


def matter_tests(data):
    """Post hoc cross-checks in common Einstein units. No extra predictions."""
    records = data["currents"]
    require([d["n"] for d in records] == list(GRIDS), "matter coverage")
    balance = momentum = 0.
    for d, packet in zip(records, data["transport"], strict=True):
        require([m["order"] for m in d["measures"]] == [20, 40], "matter quadrature")
        for a, b in zip(d["measures"], packet["measures"], strict=True):
            for w, rows in zip(a["windows"], b["windows"], strict=True):
                parts = np.array(w["canonical"])
                local = np.array(w["proper"])
                require(parts.shape == local.shape == (5, 4)
                        and len(w["metric"]) == len(w["defect"]) == len(w["static_part"]) == 4,
                        "matter shape")
                for key, observed in (("scalar", parts[3]), ("dual", parts[4]),
                                      ("proper_over_turn", local[3]+local[4])):
                    require(near(K*b["energy"]*np.array([r[key] for r in rows]), observed),
                            "packet cross-check")
                s = w["sigma"]
                balance = max(balance, abs(s["initial"]-s["final"]+s["work"]-parts[0, -1]))
                mismatch = abs(parts.sum(axis=0)-np.array(w["metric"]))
                require(np.all(mismatch <= np.array(w["defect"])+1e-14), "momentum bound")
                momentum = max(momentum, max(w["defect"]))
    require(balance < 1e-9 and momentum < 1e-8, "support checks")
    grid_gap = 0.
    for pair in (records[:2], records[2:]):
        estimates = [m for d in pair for m in d["measures"]]
        for trial in estimates[:-1]:
            for w, ref in zip(trial["windows"], estimates[-1]["windows"], strict=True):
                for key in ("canonical", "proper", "static_part"):
                    grid_gap = max(grid_gap, abs(np.array(w[key])-ref[key]).max())
    require(grid_gap < .0001, "matter refinement")
    return dict(balance=float(balance), momentum=float(momentum), grid_gap=float(grid_gap))


def score(data):
    json.dumps(data, allow_nan=False)
    require(len(data["transport"]) == 4 and len(data["map"]) == 6, "run count")
    for i, record in enumerate(data["transport"]):
        require(near(record["turn"], data["map"][(0, 1, 3, 4)[i]]["turn"]), "turn alignment")
    return dict(matter=matter_tests(data), map_gaps=validate_cones(data["map"], False),
                deep_gaps=validate_cones(data["deep"], True),
                receivers=map_tests(data["map"]), transfer=transport_tests(data["transport"]))


def collect(root):
    def read(name):
        return json.loads((root/(name+".json")).read_text())
    results = {k: [read(f"{k}_{variant}_{n}") for n, variant in RUNS] for k in ("map", "deep")}
    results["transport"] = read("transport")
    results["currents"] = read("currents")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path)
    parser.add_argument("--out", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    data = collect(args.root) if args.root else json.loads(args.out.read_text())
    result = score(data)
    if args.root:
        args.out.write_text(json.dumps(data, allow_nan=False)+"\n")
    print(json.dumps(result, indent=2, allow_nan=False))
