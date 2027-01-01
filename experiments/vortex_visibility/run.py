"""Retarded time at a fixed equatorial receiver. See docs/vortex_visibility.md."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from experiments.closure_ledger import vortex_focus_probe as focus
from geometrodynamics.bulk.vortex_receiver import Receiver, Packet

HERE = Path(__file__).parent
GRIDS = ((80, 96), (112, 128))
TARGETS = [1, 2, 4, 8, 16, 32, 64, 100]
CONFIG = {"base": (120, .48, .006), "fine": (240, .48, .003),
          "wider": (280, .56, .003)}


def optical(p, width):
    def inverse(ell):
        return 1/p["fields"](np.array([ell]))["N"][0]
    return quad(inverse, p["end"]-width, p["end"], epsabs=1e-10, epsrel=1e-10)[0]


def retarded(history, t, lapse):
    """No extrapolation. Linear interpolation between #434 output samples."""
    times = history["t_over_T"]
    i = np.searchsorted(times, t)
    if i == 0 or i >= len(times) or not np.all(np.diff(times) > 0):
        raise ValueError("outside emission history")

    def at(key):
        return float(np.interp(t, times, history[key]))

    return dict(emission=t, radius=at("tip_over_b"), speed=at("dR_dtau"),
                curvature=at("b4K_tip"), shift=at("tip_lapse")/lapse,
                bracket=[float(times[i-1]), float(times[i])])


def emission_history(n):
    return np.genfromtxt(focus.PARENT/f"replay_{n}.csv", delimiter=",", names=True)


def emission_range(history, rows):
    lo, hi = rows[0]["emission"], rows[-1]["emission"]
    mid = history[(lo < history["t_over_T"]) & (history["t_over_T"] < hi)]
    return dict(samples=len(mid),
                max_curvature=max([r["curvature"] for r in rows]+list(mid["b4K_tip"])),
                min_speed=min([r["speed"] for r in rows]+list(mid["dR_dtau"])))


def evolve(parent, seed, period, distance, variant):
    if not focus.opening.accurate(seed["err"]):
        raise ValueError("unresolved handoff")
    cells, width, cap = CONFIG[variant]
    m = Receiver(parent.p, cells, width)
    buffer = optical(m.p, width)
    history = emission_history(parent.n)
    start = float(seed["t"])
    z = m.transfer(parent, seed)
    volume = z[0, 1, 0]+3*z[0, 2, 0]
    eta = tau = 0.
    peaks = np.zeros(2)
    largest_expansion = -np.inf
    rows = []
    for step in range(5000):
        if not np.isfinite(z).all() or eta >= buffer:
            raise ArithmeticError("domain")
        v = z[1, :, 0]
        log_area = z[0, 1, 0]+3*z[0, 2, 0]-volume
        lapse = np.exp(z[0, 0, 0])
        slope = v[1]+3*v[2]
        largest_expansion = max(largest_expansion, slope/lapse)
        scale = m.p["b"]**-2+z[1, 0]**2+z[1, 1]**2+3*z[1, 2]**2
        residual = abs(m.rhs(eta, z, True)/scale)
        peaks = np.maximum(peaks, residual[:, :3].max(axis=1))
        if not np.isfinite(peaks).all() or peaks.max() >= .0001 or slope >= 0:
            raise ArithmeticError((step, eta, log_area, peaks, slope))
        target = TARGETS[len(rows)]
        gap = log_area+np.log(target)
        if abs(gap) < 1e-11:
            emitted = retarded(history, (start+eta-distance)/period, lapse)
            rows.append(dict(factor=target, eta=eta, arrival=start+eta, proper=tau,
                             lapse=lapse, expansion=slope/lapse,
                             sphere=np.exp(z[0, 2, 0]), circle=np.exp(z[0, 1, 0]),
                             **emitted))
            if target == TARGETS[-1]:
                break
            gap = np.log(TARGETS[len(rows)]/target)
        h = min(m.step/8, cap/-slope, gap/-slope)
        # Retry to hit the area exactly, always from the same state.
        for _ in range(8):
            new = m.advance(eta, z, h)
            over = new[0, 1, 0]+3*new[0, 2, 0]-volume+np.log(TARGETS[len(rows)])
            if over >= -1e-11:
                break
            h -= over/(new[1, 1, 0]+3*new[1, 2, 0])
        if h <= 0 or over < -1e-11:
            raise ArithmeticError("event step")
        tau += h*(lapse+np.exp(new[0, 0, 0]))/2
        eta += h
        z = new
    else:
        raise ArithmeticError("no crossing")
    return dict(n=parent.n, variant=variant, steps=step, start=start, period=period,
                distance=distance, buffer=buffer, max_tilt=eta*max(abs(m.fx)),
                incoming=seed["err"].tolist(), peaks=peaks.tolist(), largest_expansion=largest_expansion,
                rows=rows, **emission_range(history, rows))


def score(runs):
    expected = [(n, k) for a, b in GRIDS for n, k in
                ((a, "base"), (b, "fine"), (b, "wider"))]
    if [(r["n"], r["variant"]) for r in runs] != expected:
        raise ValueError("wrong grids")
    for r in runs:
        rows = r["rows"]
        if len(rows) != len(TARGETS):
            raise ValueError("missing receiver event")
        if not all(np.isfinite(x) for row in rows for x in row.values()
                   if not isinstance(x, list)):
            raise ValueError("nonfinite event")
        history = emission_history(r["n"])
        initial = rows[0]
        t = r["start"]/r["period"]
        for column, value in (("theta_eq", initial["expansion"]),
                              ("log_sphere", np.log(initial["sphere"]))):
            reference = np.interp(t, history["t_over_T"], history[column])
            if not np.isclose(reference, value, rtol=1e-5, atol=1e-8):
                raise ValueError("inconsistent handoff")
        if not (len(r["incoming"]) == 6 and focus.opening.accurate(r["incoming"])
                and 1.7484 < r["distance"] < 1.7485 and 19.9967 < r["period"] < 19.9969
                and rows[0]["eta"] == rows[0]["proper"] == 0 and [x["factor"] for x in rows] == TARGETS
                and len(r["peaks"]) == 2 and all(0 <= e < .0001 for e in r["peaks"])
                and 0 < r["max_tilt"] < 1 and rows[-1]["eta"] < r["buffer"]
                and r["samples"] > 0 and r["largest_expansion"] < 0
                and r["max_curvature"] >= max(x["curvature"] for x in rows)
                and r["min_speed"] <= min(x["speed"] for x in rows)):
            raise ValueError("failed receiver checks")
        for x in rows:
            if not (0 < x["shift"] and x["curvature"] > 0 and x["lapse"] > 0
                    and x["expansion"] < 0 and x["bracket"][0] <= x["emission"] <= x["bracket"][1]
                    and abs(x["arrival"]-x["eta"]-r["start"]) < 1e-10
                    and abs(x["emission"]*r["period"]+r["distance"]-x["arrival"]) < 1e-10
                    and abs(x["factor"]*x["circle"]*x["sphere"]**3/
                            (rows[0]["circle"]*rows[0]["sphere"]**3)-1) < 2e-10):
                raise ValueError("wrong receiver event")
            actual = retarded(history, x["emission"], x["lapse"])
            for key, value in actual.items():
                if not np.allclose(value, x[key], rtol=1e-12, atol=1e-12):
                    raise ValueError("emitter mismatch")
        if any(not np.isclose(r[k], v, rtol=1e-12, atol=1e-12)
               for k, v in emission_range(history, rows).items()):
            raise ValueError("emission range")
        if any(not np.all(np.diff([x[k] for x in rows]) > 0)
               for k in ("proper", "eta", "emission")):
            raise ValueError("clock order")
    gaps = {}
    for key, cap in (("arrival", .002), ("radius", .01), ("shift", .05), ("curvature", .05)):
        def diff(a, b):
            return abs(a-b) if key == "arrival" else abs(a/b-1)

        gaps[key] = max(diff(x[key], y[key]) for i in (1, 4) for j in (i-1, i+1)
                        for x, y in zip(runs[j]["rows"], runs[i]["rows"], strict=True))
        if gaps[key] >= cap:
            raise ValueError(("refinement", key, gaps[key]))
    return dict(gaps=gaps, area=all(r["rows"][-1]["eta"] < .2 for r in runs),
                early=all(11 < r["rows"][-1]["radius"] < 13 and r["max_curvature"] < 150
                          and r["min_speed"] > 0 for r in runs))


def generate(cache=None):
    p, modes = focus.opening.setup()
    distance = optical(p, p["end"])
    runs = []
    for a, b in GRIDS:
        for n in (a, b):
            if cache is None:
                parent, seed = focus.reconstruct(p, modes, n)
            else:
                parent = Packet(p, n)
                with np.load(cache/f"s{n}.npz") as data:
                    seed = dict(data)
            for variant in (["base"] if n == a else ["fine", "wider"]):
                row = evolve(parent, seed, modes.time, distance, variant)
                print(n, variant, row["peaks"], row["rows"][-1], flush=True)
                runs.append(row)
    return dict(runs=runs, checks=score(runs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--out", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    if args.run:
        result = generate(args.cache)
        args.out.write_text(json.dumps(result, allow_nan=False, indent=2)+"\n")
    else:
        result = json.loads(args.out.read_text())
    checks = score(result["runs"])
    if checks != result["checks"]:
        raise ValueError("archive mismatch")
    print(checks)
