"""Follow the inner contracting patch. See docs/vortex_focus_protocol.md."""

import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_opening_probe as opening
from geometrodynamics.bulk.neck_focus import Patch, reduced_crossings
from geometrodynamics.waves.vortex_packet import K, pull

ROOT = Path(__file__).parent
PARENT = ROOT/"runs/20261226_vortex_opening_probe"
RADII = [3., 2.]+[2.**-i for i in range(23)]
# Each variant uses the same physical coordinates before remeshing.
CONFIG = {"coarse": (.0005, .009, .04), "fine": (.00025, .0045, .04),
          "buffer": (.00025, .0045, .048), "zoom": (.0005, .009, .04)}
FIELDS = ("radius speed lapse curvature q ricci bound_fraction axis axis_rate a chi scalar "
          "q_kinetic magnetic E Eprime Pi_prime w rt w_ratio").split()
ERRORS = "H M b2H b2M edge_H edge_M edge_b2H edge_b2M axis axis_rate".split()


def parent_record(n):
    runs = json.loads((PARENT/"probe.json").read_text())["runs"]
    row = next(r for r in runs if r["n"] == n and r["replay"])
    return next(e for e in row["events"] if e["name"] == "back3")["cross"]


def acceptable(errors):
    return bool(np.isfinite(errors).all() and
                max(np.abs(np.asarray(errors)[[0, 1, 4, 5, 8, 9]])) < 1.e-5)


def hit_step(model, y, v, ds, target):
    """Land on an inward event by retrying a shorter step in the rescaled clock."""
    tip = model.tip[0]
    for attempt in range(8):
        state, clocks = model.step(y, v, ds)
        error = tip@state[0, 2]-np.log(target)
        if error > 0 and attempt == 0:
            return state, clocks, False
        if abs(error) < 2e-13:
            return state, clocks, True
        ds -= error/((tip@state[1, 2])*model.clock(*state)[0])
        if ds <= 0:
            raise ValueError("invalid crossing bracket")
    raise ArithmeticError("failed to land on radius")


def follow(parent, seed, variant, *, observer=None):
    p = parent.p
    variant, _, extra = variant.partition("_")
    h, cap, edge = CONFIG[variant]

    def grid(level):
        return (Patch(p, h/2**level, edge, level, q) for q in (False, True))

    if not opening.accurate(seed["err"]):
        raise ValueError("invalid incoming solution")
    m, check = grid(0)
    y, v = m.transfer(parent, seed["y"], seed["v"])
    maxima = np.zeros(len(ERRORS))
    events, trace = [], []
    elapsed = span = 0.
    horizon = m.horizon
    reversal = None
    peak = magnetic_peak = 0.
    reason = "limit"
    event = False
    for i in range(12000):
        radius = np.exp(m.tip[0]@y[2])
        level = m.level
        late = max(level-18, 0) if extra else 0
        if radius < (.45 if variant == "zoom" else .65)*.59**(level-late)*.74**late:
            y, v = m.refine(y, v)
            m, check = grid(m.level+1)
            horizon = min(horizon, m.horizon)
        tip = m.tip[0]
        clock, lapse = m.clock(y, v)
        errors = np.abs(np.r_[m.errors(y, v), check.errors(y@check.I.T, v@check.I.T),
                              m.axis(y), m.axis(v)*clock])
        maxima = np.maximum(maxima, errors)
        rt, wt = tip@v[2], tip@v[1]
        E = m.imbalance(y, v)[0]
        magnetic = lapse**2*(tip@m.h)*radius**-6/rt**2
        magnetic_peak = max(magnetic_peak, magnetic)
        peak = max(peak, magnetic*(1+E*E))
        if not acceptable(maxima) or horizon <= 0 or rt >= 0:
            reason = "constraint" if not acceptable(maxima) else ("buffer" if horizon <= 0 else "rate")
            break
        if observer is not None:
            observer(m, y, v, dt if i else 0., len(events) if event else None)
        if i and reversal is None and last_wt > 0 >= wt:
            reversal = last_radius+(radius-last_radius)*last_wt/(last_wt-wt)
        if event or i % 40 == 0:
            point = dict(zip(FIELDS, m.read(y, v)+m.imbalance(y, v), strict=True))
            if not np.isfinite(list(point.values())).all():
                raise ArithmeticError("invalid geometry")
            trace.append([i, m.level, elapsed, *point.values(), *errors])
            if event:
                point.update(interval=span/p["b"], maxima=maxima.tolist(), index=len(trace)-1,
                             peak=peak, magnetic_peak=magnetic_peak, reversal=reversal)
                events.append(point)
                span = 0.
                if len(events) == len(RADII):
                    reason = "complete"
                    break
        last_wt, last_radius = wt, radius
        ds = min(cap, .36*m.spacing/(max(m.N)*clock))
        (y, v), (dt, du), event = hit_step(m, y, v, ds, RADII[len(events)])
        # Subtract travel times locally. Never difference late absolute timestamps.
        horizon -= dt
        elapsed += dt
        span += du
    return dict(n=parent.n, variant=variant+("_extra" if extra else ""), incoming=seed["err"].tolist(),
                start=float(seed["t"]), reason=reason, steps=i, events=events, trace=trace,
                end_radius=radius, end_errors=errors.tolist())


def reduction(row, p):
    points = row["events"]
    start = next(a for a in points if a["radius"] < .07)
    subset = [a for a in points if a["radius"] < .06]
    coupling = pull(p)/(2*np.sqrt(p["q2"]))
    reduced = reduced_crossings(start, [a["radius"] for a in subset], coupling)
    for a, result in zip(subset, reduced["crossings"]):
        result["measured_ratio"] = np.exp(a["w"]-start["w"])*(a["radius"]/start["radius"])**3*a["rt"]/start["rt"]
        result["measured_a"] = a["a"]
    return reduced


def reconstruct(p, modes, n, **replay_options):
    incoming_data = opening.incoming_solution(p, modes, n, True, **replay_options)
    trial, parent, _, (y, v), t, dt, incoming, _, _ = incoming_data
    model = trial.model
    scale = 2*K*modes.circle*parent["energy"]
    tip = model.tip[0]
    for _ in range(30000):
        radius = np.exp(tip@y[2])
        errors = opening.monitor(trial, y, v, scale)[2]
        incoming = np.maximum(incoming, np.abs(errors))
        if not opening.accurate(incoming):
            raise ArithmeticError(f"parent failed before handoff {incoming}")
        if radius < 6 and tip@v[2] < -5:
            return model, dict(t=t, y=y, v=v, err=incoming)
        h = min(dt, .0025/max(.1, np.max(abs(v[:3]))))
        y, v = opening.rk4(model, y, v, h)
        t += h
    raise ArithmeticError("missing inward handoff")


def passed_point(a, target):
    return (abs(a["radius"]/target-1) < 1.e-10 and a["speed"] < 0 and a["interval"] > 0
            and a["curvature"] > 0 and acceptable(a["maxima"])
            and np.isfinite([a[k] for k in FIELDS]+[a["interval"]]).all())


def judge(rows):
    """Require all variants, original handoff checks and a contiguous prefix."""
    index = {r["variant"].split("_")[0]: r for r in rows}
    if len(rows) != 4 or set(index) != set(CONFIG):
        raise ValueError("expected coarse, fine, buffer and zoom")
    fine = index["fine"]
    n = fine["n"]
    if n not in (96, 128) or any(r["n"] != (n-16 if key == "coarse" else n)
                                for key, r in index.items()):
        raise ValueError("wrong parent grids")
    if len({r["variant"].endswith("_extra") for r in rows}) != 1:
        raise ValueError("different refinement schedules")
    for r in rows:
        if not opening.accurate(r["incoming"]):
            raise ValueError("inaccurate handoff")
    verified, gaps = [], []
    for i, target in enumerate(RADII):
        if any(len(r["events"]) <= i for r in rows):
            break
        points = [r["events"][i] for r in rows]
        if not all(passed_point(a, target) for a in points):
            break
        if i == 0:
            parents = [parent_record(r["n"]) for r in rows]
            if any(abs(a["speed"]/p[3]-1) >= .02 or abs(a["curvature"]/p[5]-1) >= .05
                   for a, p in zip(points, parents)):
                break
        ref = fine["events"][i]
        gap = [max(abs(a[key]/ref[key]-1) for a in points)
               for key in ("speed", "curvature", "interval")]
        if i == 0:
            gap[2] = None  # Handoffs take place at slightly different radii.
        if gap[0] >= .02 or gap[1] >= .05 or (i and gap[2] >= .02):
            break
        gaps.append(gap)
        verified.append(target)
    p1 = p2 = None
    if 1. in verified:
        p1 = all(r["events"][2]["curvature"] > r["events"][0]["curvature"] for r in rows)
    if .25 in verified:
        p2 = all(r["events"][4]["curvature"] > r["events"][2]["curvature"]
                 and r["events"][4]["speed"] < r["events"][2]["speed"] for r in rows)
    scores = []
    if 2.**-19 in verified:
        for row in rows:
            ref = row["events"][6]
            finish = row["events"][21]
            reduced = row["reduced"]
            pred = reduced["crossings"][14]
            if abs(pred["radius"]*2**19-1) > 1e-10:
                raise ValueError("misaligned reduced comparison")
            electric = [abs(reduced["reversal"]/finish["reversal"]-1)
                        if finish["reversal"] else None, abs(pred["a"]/finish["a"]-1),
                        abs(pred["ratio"]/pred["measured_ratio"]-1)]
            magnetic = None
            for j, point in enumerate(row["events"][:len(verified)]):
                if point["reversal"] and point["magnetic_peak"] > .1 and point["magnetic"] < .001:
                    ratio = 1+2*ref["a"]
                    measured = reduced["crossings"][j-7]["measured_ratio"]
                    magnetic = dict(radius=RADII[j], a_error=abs(-ref["a"]/ratio/point["a"]-1),
                                    ratio_error=abs(ratio/measured-1))
                    break
            scores.append(dict(variant=row["variant"], magnetic=magnetic, electric=electric,
                               passed=bool(finish["peak"] > .1 and finish["w_ratio"] > 0
                                           and all(x is not None and x < .05 for x in electric))))
    return dict(phase=int(n == 128), extra=fine["variant"].endswith("_extra"),
                verified=verified, gaps=gaps, through_one=p1, through_quarter=p2, scores=scores)


def save(rows, out):
    out.mkdir(exist_ok=True, parents=True)
    results = []
    for n, extra in [(96, False), (128, False), (96, True)]:
        group = [r for r in rows if r["n"] in (n-16, n) and r["variant"].endswith("_extra") == extra]
        results.append(judge(group))
    summary = []
    for row in rows:
        filename = f"{row['variant']}_{row['n']}.csv"
        columns = ["step", "level", "coordinate_elapsed", *FIELDS, *["abs_"+k for k in ERRORS]]
        np.savetxt(out/filename, row["trace"], fmt="%.12g", delimiter=",",
                   header=",".join(columns), comments="")
        summary.append(dict({k: v for k, v in row.items() if k != "trace"}, file=filename))
    data = dict(runs=summary, checks=results, maxima_order=ERRORS,
                gap_order=["speed", "curvature", "interval"],
                electric_order=["reversal_radius", "slope", "harmonic_rate_ratio"])
    (out/"probe.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def main(out):
    p, modes = opening.setup()
    rows = []
    for n in (80, 96, 112, 128):
        model, seed = reconstruct(p, modes, n)
        variants = ["coarse"] if n in (80, 112) else ["fine", "buffer", "zoom"]
        if n < 100:
            variants += [k+"_extra" for k in variants]
        for key in variants:
            row = follow(model, seed, key)
            if len(row["events"]) >= 22:
                row["reduced"] = reduction(row, p)
            rows.append(row)
    save(rows, out)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_focus_probe"))
    main(parser.parse_args().out)
