"""Run with --output DIR, or rescore the accompanying archive without evolving."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from scipy.interpolate import CubicSpline

from . import rays, scan

HERE = Path(__file__).parent
NS = tuple(n for n, _ in scan.GRIDS)
LIMITS = np.array([1e-7, 1e-7, 1e-7, 1e-5])
SCREENS = ("section", "bulk")


def index(rows, fields, expected):
    found = {tuple(r[k] for k in fields): r for r in rows}
    if len(rows) != len(found) or set(found) != set(expected):
        raise ValueError("incomplete or duplicate records")
    return found


def arrays(data, shape):
    a = np.asarray(data, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError("incomplete or nonfinite data")
    return a


def small(error):
    e = arrays(error, (4,))
    return bool(np.all((0 <= e) & (e < LIMITS)))


def resolved(values, floor=1e-7):
    x, y = values
    return abs(y) > max(floor, 5*abs(x-y))


def apply_gates(pulses):
    for (X, n, sign), row in pulses.items():
        if not (row["steps"] == dict(scan.GRIDS)[n] and small(row["errors"])
                and abs(row["energy"]/(X*2.4531196060561406e-8)-1) < 1e-8
                and 0 < row["reserve"] <= 1 and 0 <= row["flux_error"] < 1e-10
                and 0 <= row["duration"] <= .8 and 0 <= row["when"] <= .8):
            return False
        trace = np.asarray(row["peak_trace"])
        if trace.ndim != 2 or len(trace) < 4 or trace.shape[1] != 2:
            raise ValueError("missing peak samples")
        t, c = trace.T
        if not (np.all(np.diff(t) > 0) and t[0] < row["when"] < t[-1]
                and abs(CubicSpline(t, c)(row["when"])-row["peak"]) < 1e-8):
            return False
    return True


def scan_result(pulses, beams):
    estimates = []
    for sign in scan.SIGNS:
        points = []
        for X in scan.ENERGIES:
            values = [pulses[X, n, sign]["peak"] for n in NS]
            if abs(values[1]-values[0]) >= .0001 or not resolved(values, 1e-5):
                return None, []
            points.append(values[1])
        flips = np.flatnonzero(np.diff(np.sign(points)) > 0)
        if len(flips) != 1 or points[0] >= 0 or points[-1] <= 0:
            return False, []
        i = int(flips[0])
        lo, hi = scan.ENERGIES[i:i+2]
        estimates.append([lo, hi, lo-(hi-lo)*points[i]/(points[i+1]-points[i])])
    for sign in scan.SIGNS:
        common = [beams[n, sign, 0.]["axis_C"] for n in NS]
        if not resolved(common, 1e-5):
            return None, estimates
        if sign*common[1] <= 0 or sign*pulses[175, NS[1], sign]["peak"] <= 0:
            return False, estimates
    return estimates[0][2] < estimates[1][2], estimates


def optics_ok(beams, pulses):
    for (n, sign, shift), row in beams.items():
        if row["caustic"] is not None:
            return False
        if not (abs(row["u"]-shift-pulses[175, n, 1]["when"]) < 1e-10
                and 0 <= row["orbit_error"] < 1e-4 and row["minimum"] > 0
                and abs(row["centre_C"]-row["axis_C"]) < 1e-4):
            return False
        z = arrays(row["history"], (101, 8))
        if (not np.allclose(z[:, 0], np.linspace(-.5, .5, 101), rtol=0, atol=1e-12)
                or np.min(z[:, 1:3]) <= 0 or not np.allclose(z[0, 1:5], [1, 1, 0, 0])):
            return False
        r, w = z[-1, 1:3]
        for j, area, col in (("section", r*r, 3), ("bulk", r**3*w, 4)):
            m = row[j]
            balance = m["expansion"]+m["ricci"]+m["shear"]+m["dilution"]
            if not (0 <= m["residual"] < 1e-5 and abs(abs(balance)-m["residual"]) < 1e-10
                    and abs(m["log_area"]-np.log(area)) < 1e-10
                    and abs(m["expansion"]-z[-1, col]) < 1e-10):
                return False
            other = beams[NS[1], sign, shift][j]
            if any(abs(m[k]-other[k]) >= 1e-4 for k in ("log_area", "expansion")):
                return False
    return True


def late(pulses):
    for sign in scan.SIGNS:
        rows = [pulses[175, n, sign] for n in NS]
        for row in rows:
            history = arrays(row["history"], (31, 2))
            if not (small(row["all_errors"]) and row["tip"] > 0
                    and abs(np.log(row["tip"])-history[-1, 0]) < 1e-10
                    and abs(row["circle"]-history[-1, 1]+history[0, 1]) < 1e-10):
                return None
        if (abs(np.log(rows[0]["tip"]/rows[1]["tip"])) >= .001
                or abs(rows[0]["circle"]-rows[1]["circle"]) >= .001):
            return None
    return all(abs(pulses[175, n, sign]["tip"]-1) < .1 and abs(pulses[175, n, sign]["circle"]) < .05
               for sign in scan.SIGNS for n in NS)


def judge(data):
    json.dumps(data, allow_nan=False)
    pulses = index(data["pulses"], ("X", "n", "sign"),
                   [(x, n, j) for x in scan.ENERGIES for n in NS for j in scan.SIGNS])
    beams = index(data["beams"], ("n", "sign", "shift"),
                  [(n, j, t) for n in NS for j in scan.SIGNS for t in rays.SHIFTS])
    result = dict.fromkeys(("P1", "P2", "P3", "P4", "P5"))
    if not apply_gates(pulses):
        return result
    result["P5"] = late(pulses)
    if not optics_ok(beams, pulses):
        return result
    result["P1"], result["thresholds"] = scan_result(pulses, beams)
    central = [beams[n, j, 0.] for n in NS for j in scan.SIGNS]
    result["P2"] = all(z["section"]["log_area"] > 0 and z["section"]["expansion"] > 0
                       and z["section"]["ricci"] < 0 for z in central)
    result["P3"] = all(z["bulk"]["log_area"] < 0 and z["bulk"]["expansion"] < 0
                       and z["bulk"]["shear"] > -.05*z["bulk"]["expansion"] for z in central)
    # Require the same resolution margin for signs and the shear threshold
    # as for differences of log areas. Keep an unresolved score distinct.
    for key, metrics in [
        ("P2", (lambda x: x["section"]["log_area"], lambda x: x["section"]["expansion"],
                lambda x: x["section"]["ricci"])),
        ("P3", (lambda x: x["bulk"]["log_area"], lambda x: x["bulk"]["expansion"],
                lambda x: x["bulk"]["shear"]+.05*x["bulk"]["expansion"])),
    ]:
        if not all(resolved([metric(beams[n, j, 0.]) for n in NS])
                   for j in scan.SIGNS for metric in metrics):
            result[key] = None
    order = []
    for shift in rays.SHIFTS:
        for section in SCREENS:
            gaps = [beams[n, -1, shift][section]["log_area"]-beams[n, 1, shift][section]["log_area"]
                    for n in NS]
            answer = gaps[1] > 0 if resolved(gaps) else None
            if shift == 0 and section == "section":
                result["P4"] = answer
            order.append(dict(shift=shift, screen=section, minus_larger=answer, differences=gaps))
    return dict(result, ordering=order)


def save(data, output):
    result = judge(data)
    output.mkdir(exist_ok=True, parents=True)
    (output/"scores.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    # One record per line for local comparisons.
    with (output/"records.jsonl").open("w") as stream:
        for kind in ("pulses", "beams", "dense", "quiet"):
            for row in ([data[kind]] if kind == "quiet" else data[kind]):
                print(json.dumps([kind, row], separators=(",", ":"), allow_nan=False), file=stream)
    return result


def read(folder=HERE):
    data = dict(pulses=[], beams=[], dense=[])
    for line in (folder/"records.jsonl").read_text().splitlines():
        kind, row = json.loads(line)
        if kind == "quiet":
            data[kind] = row
        else:
            data[kind].append(row)
    return data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.output is None:
        result = judge(read())
    else:
        with TemporaryDirectory() as tmp:
            scan.run(tmp, args.workers)
            scan.dense_pair(Path(tmp)/"dense")
            result = save(rays.collect(Path(tmp), scan.GRIDS, scan.SIGNS), args.output)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
