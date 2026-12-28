"""Follow the two contracting packet launches past tip doubling. See docs/vortex_opening_protocol.md."""

import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger.vortex_return_probe import ReturnTrial, setup
from geometrodynamics.bulk.neck_opening import Radau5, geometry, rk4
from geometrodynamics.waves.vortex_packet import K

ROOT = Path(__file__).parent
RETURN = ROOT/"runs/20261226_vortex_return_probe"
# Parent max step, fifth-order replay max step, explicit continuation ceiling.
GRIDS = {80: (.018, .036, .002), 96: (.014, .029, .0012),
         112: (.012, .025, .0011), 128: (.010, .021, .0008)}


def checkpoint(n):
    data = json.loads((RETURN/"probe.json").read_text())
    parent = next(r for r in data["runs"] if r["n"] == n and r["sign"] == -1)
    continuation = next(r for r in data["exploratory_tip"] if r["n"] == n)
    return parent, continuation


def diagnose(m, y, v, b):
    g = geometry(m, y, v)
    tip = m.tip[0]
    plus, minus = g["plus"], g["minus"]
    N_eq = np.exp(m.eq[0]@y[0])
    eq = (m.eq[0]@(v[1]+3*v[2]))/N_eq
    # A regular axis has divergent opposite expansions. Include the equator exactly.
    out = np.r_[plus, eq]
    inc = np.r_[minus, eq]
    trapped = np.maximum(out, inc) < 0
    anti = np.minimum(out, inc) > 0
    bands = np.count_nonzero(trapped[1:] & ~trapped[:-1])+int(trapped[0])
    # The angular sectional curvature must tend to (1+R_tau²)/R² on the axis.
    radius = b*np.exp(tip@y[2])
    rate = radius*(tip@v[2])/(m.p["lapse"]*np.exp(tip@y[0]))
    identity = (tip@g["angular"])*radius**2/(1+rate**2)-1
    inner = m.ell <= b
    # A fixed background coordinate, bracketed on each grid. Requiring both
    # neighbours to be trapped avoids inferring a sign from interpolation.
    i = np.searchsorted(m.ell, b/2)
    near = slice(i-1, i+1)
    return [b**4*(tip@g["K"]), b**4*max(abs(g["K"])), b**2*(tip@g["ricci"]),
            b**2*max(abs(g["trace_error"])), identity, eq, min(out), max(inc),
            int(bands), int(any(anti)), max(np.minimum(out, inc)), min(np.maximum(out, inc)),
            min(np.maximum(plus, minus)[inner]), max(np.minimum(plus, minus)[inner]),
            max(plus[near]), max(minus[near])]


HEADER = ("t_over_T,tau_over_b,tip_over_b,dR_dtau,tip_lapse,log_circle,log_sphere,"
          "energy,C,M,axis,axis_rate,direct_energy,b4K_tip,b4_max_abs_K,b2Ricci_tip,"
          "ricci_trace_error,axis_angular_error,theta_eq,min_plus,max_minus,trapped_bands,"
          "anti_trapped,max_min_theta,min_max_theta,inner_trap,inner_anti,"
          "near_plus_upper,near_minus_upper")


def monitor(trial, y, v, scale):
    m, check = trial.model, trial.check
    a, u = [(trial.interpolate@z[..., None])[..., 0] for z in (y, v)]
    ham, mom = check.rhs(a, u, True)
    C, M = np.max(np.abs([ham, mom]), axis=1)*m.p["b"]**2
    direct = -2*check.integral@(np.exp(a[1]+3*a[2]-a[0])*ham)/scale
    return a, u, [check.energy(a, u)/scale, C, M, m.axis(y), m.axis(v), direct]


def accurate(errors):
    a = np.abs(errors)
    return bool(np.isfinite(a).all() and max(a[1:5]) < 1e-6 and max(a[0], a[5]) < .02)


def advance(trial, parent, seed, t, dt, replay=True, incoming=None):
    """Track the unreprojected fields through first turnover or numerical loss."""
    m, check = trial.model, trial.check
    b, T = m.p["b"], trial.modes.time
    y, v = seed
    start = t
    tau = 0.
    scale = 2*K*trial.modes.circle*parent["energy"]
    maxima = np.zeros(6) if incoming is None else np.array(incoming)
    trace, events = [], []
    last = 0.
    if np.exp(m.tip[2]@y[2]) >= 2:
        raise ValueError('checkpoint must precede doubling')
    previous_rate = 0.
    turned = False
    min_rate = np.inf
    next_sample = t
    reason = "time"
    # Shorten the step as the proper clock changes and contraction accelerates.
    for i in range(30000):
        tip = m.tip[0]
        lapse = m.p["lapse"]*np.exp(tip@y[0])
        radius = np.exp(tip@y[2])
        rate = radius*b*(tip@v[2])/lapse
        a, u, errors = monitor(trial, y, v, scale)
        maxima = np.maximum(maxima, np.abs(errors))
        if not np.isfinite(maxima).all():
            raise ArithmeticError("nonfinite constraint")
        turn = last >= 2 and not turned and previous_rate > 0 >= rate
        turned = bool(turned or turn)
        if radius >= 2:
            min_rate = min(min_rate, rate)
        event = next((r for r in (2, 4, 8, 10, 12, 14) if last < r <= radius), None)
        if turn:
            event = "turn"
        if turned:
            for target in (14, 12, 10, 8, 6, 4, 3, 2):
                if last > target >= radius:
                    event = f"back{target}"
        if not accurate(maxima):
            reason = "constraint"
        elif t-start >= 6 or i == 29999:
            reason = "limit"
        if event or t >= next_sample or reason != "time":
            values = [t/T, tau/b, radius, rate, lapse, m.eq[1]@y[1], m.eq[2]@y[2],
                      *errors, *diagnose(check, a, u, b)]
            trace.append(values)
            if event:
                # Interpolate observables between consecutive steps at fixed R or zero rate.
                col = 3 if turn else 2
                target = 0 if turn else int(str(event).removeprefix("back"))
                before = np.array([old_t/T, old_tau/b, last, previous_rate, old_lapse,
                                   *diagnose(check, old_a, old_u, b)[:3]])
                after = np.array(values[:5]+values[13:16])
                fraction = (target-before[col])/(after[col]-before[col])
                cross = before+fraction*(after-before)
                events.append(dict(name=event, index=len(trace)-1, maxima=maxima.tolist(),
                                   minimum_rate=min_rate, cross=cross.tolist()))
            if reason != "time":
                break
            next_sample = t+min(.02, .015/max(abs(tip@v[2]), .1))
        old_a, old_u, old_t, old_tau, old_lapse = a, u, t, tau, lapse
        last, previous_rate = radius, rate
        h = min(dt, .0025/max(.1, np.max(abs(v[:3]))))
        y, v = rk4(m, y, v, h)
        tau += h*(lapse+m.p["lapse"]*np.exp(tip@y[0]))/2
        t += h
    return dict(n=m.n, phase=parent["phase"], replay=replay, dt=dt, steps=int(i),
                events=events, end=reason, trace=trace)


def incoming_solution(p, modes, n, replay, *, grid=None, stepper=Radau5, initial=None):
    """Reconstruct the same incoming sample by either of two integration methods."""
    original, maximum, dt = GRIDS[n] if grid is None else grid
    trial = ReturnTrial(p, modes, n, original)
    parent, cont = checkpoint(n)
    count, idx = parent["count"], cont["start"]
    tick = int(np.rint(np.linspace(0, 9*count//4, 361)[idx]))
    t = tick/count*modes.time
    m = trial.model
    scale = 2*K*modes.circle*parent["energy"]
    phase = parent["phase"]*np.pi/2
    y, v = (m.launch(modes, parent["J"], phase, -1) if initial is None else initial(m))
    if replay:
        steps = int(np.ceil(t/maximum))
        step = stepper(m, t/steps)
    else:
        from geometrodynamics.bulk.two_flux_evolution import Step
        steps = tick
        step = Step(m, modes.time/count, iterations=32, atol=3e-10)
    incoming = np.zeros(6)
    for i in range(steps+1):
        if i:
            y, v = step.advance(y, v)
        incoming = np.maximum(incoming, np.abs(monitor(trial, y, v, scale)[2]))
    if not accurate(incoming):
        raise ArithmeticError(f"incoming check failed at n={n}: {incoming}")
    return trial, parent, cont, (y, v), t, dt, incoming, steps, step.max_delta


def run(p, modes, n, replay):
    trial, parent, cont, seed, t, dt, incoming, steps, delta = incoming_solution(p, modes, n, replay)
    row = advance(trial, parent, seed, t, dt, replay, incoming)
    row.update(incoming_steps=steps, incoming=incoming.tolist(), max_delta=delta,
               prior_double=cont["double"], checkpoint=cont["start"])
    return row


EVENTS = (2, 4, 8, 10, 12, 14, "turn", "back14", "back12", "back10", "back8",
          "back6", "back4", "back3", "back2")


def compare(rows):
    """Last contiguous two-grid agreement. Failed or missing events cannot qualify."""
    a, b = sorted(rows, key=lambda r: r["n"])
    if a["n"] == b["n"] or any(a[k] != b[k] for k in ("replay", "phase")):
        raise ValueError("expected two resolutions of the same experiment")
    passed = []
    gaps = []
    faster = None
    for target, left, right in zip(EVENTS, a["events"], b["events"]):
        if any(e["name"] != target or not accurate(e["maxima"]) for e in (left, right)):
            break
        x, y = np.array([left["cross"], right["cross"]])
        if not np.isfinite([x, y]).all():
            break
        if target == 2:
            if max(abs(x[0]-a["prior_double"]), abs(y[0]-b["prior_double"])) >= .001:
                break
            initial = np.array([x[1], y[1]])
            rates = [x[3], y[3]]
        if isinstance(target, int) and not (min(x[3], y[3]) > 0 and
                                            all(e["minimum_rate"] > 0 for e in (left, right))):
            break
        if target == "turn":
            # A zero is located by bracketing it. Compare its radius instead of dividing by zero.
            if max(abs(x[3]), abs(y[3])) > 1e-10:
                break
        elif isinstance(target, str) and max(x[3], y[3]) >= 0:
            break
        elapsed = np.array([x[1], y[1]])-initial
        if target != 2 and min(elapsed) <= 0:
            break
        col = 2 if target == "turn" else 3
        if min(x[2], y[2]) <= 0:
            break
        gap = [0. if target == 2 else abs(elapsed[0]/elapsed[1]-1),
               abs(x[col]/y[col]-1), abs(x[5]-y[5])/max(1., abs(y[5]))]
        if not (gap[0] < .02 and gap[1] < .02 and gap[2] < .05):
            break
        if target == 4:
            faster = bool(x[3] > rates[0] and y[3] > rates[1])
        gaps.append(gap)
        passed.append(target)
    return dict(phase=a["phase"], replay=a["replay"], verified=passed, faster_at_four=faster,
                turnover="back14" in passed, gaps=gaps)


def save(rows, out):
    out.mkdir(exist_ok=True, parents=True)
    rows = sorted(rows, key=lambda r: (r["replay"], r["n"]))
    if [(r["replay"], r["n"]) for r in rows] != [(v, n) for v in (False, True) for n in GRIDS]:
        raise ValueError("incomplete run set")
    pairs = [compare(rows[i:i+2]) for i in range(0, len(rows), 2)]
    summary = []
    for row in rows:
        name = ("replay" if row["replay"] else "restart")+f"_{row['n']}.csv"
        np.savetxt(out/name, row["trace"], delimiter=",", header=HEADER, comments="", fmt="%.11g")
        entry = {k: v for k, v in row.items() if k != "trace"}
        summary.append(dict(entry, file=name))
    data = dict(runs=summary, pairs=pairs, cross_columns=HEADER.split(",")[:5]+HEADER.split(",")[13:16],
                maxima_columns=HEADER.split(",")[7:13], gap_columns=["elapsed", "rate_or_peak", "K"])
    (out/"probe.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_opening_probe"))
    args = parser.parse_args()
    background, modes = setup()
    save([run(background, modes, n, replay) for replay in (False, True) for n in GRIDS], args.out)
