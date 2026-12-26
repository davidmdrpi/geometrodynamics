"""Backreaction through the return beat. See docs/vortex_return_protocol.md."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger.vortex_packet_probe import Trial, setup
from geometrodynamics.bulk.two_flux_evolution import Step
from geometrodynamics.waves.vortex_packet import K


class ReturnTrial(Trial):
    def evolve(self, size, phase, sign, *, atol=3e-10):
        m, check, modes = self.model, self.check, self.modes
        J = size*m.p["b"]**3
        E, _ = modes.static(J, phase*np.pi/2, modes.time)
        scale = 2*K*modes.circle*E
        y, v = m.launch(modes, J, phase*np.pi/2, sign)
        count = 4*((self.count+3)//4)
        dt = modes.time/count
        step = Step(m, dt, iterations=32, atol=atol)
        errors = np.zeros(5)
        peaks = np.zeros(3)
        proper = 0.
        lapse = np.exp(m.eq[0]@y[0])
        ticks = np.rint(np.linspace(0, 9*count//4, 361)).astype(int)
        samples = set(ticks)
        states, trace = [], []
        failure = None
        for i in range(9*count//4+1):
            circle, sphere, tip = m.eq[1]@y[1], m.eq[2]@y[2], m.tip[2]@y[2]
            peaks = np.maximum(peaks, np.abs([circle, sphere, tip]))
            now = np.exp(m.eq[0]@y[0])
            if i:
                proper += dt*(lapse+now)/2
            lapse = now
            a, b = [(self.interpolate@z[..., None])[..., 0] for z in (y, v)]
            C, M = check.residual(a, b)
            residuals = [check.energy(a, b)/scale, C, M, m.axis(y), m.axis(v)]
            errors = np.maximum(errors, np.abs(residuals))
            stopped = bool(abs(circle) >= .5)
            if i in samples or stopped:
                states.append((y.copy(), v.copy()))
                trace.append([i/count, proper, circle, sphere, tip, *residuals])
            if stopped or i == 9*count//4:
                break
            try:
                y, v = step.advance(y, v)
            except RuntimeError as exc:
                failure = dict(step=i+1, reason=str(exc))
                stopped = True
                break
        return dict(failure=failure, size=size, phase=phase, sign=sign, n=m.n, dt=dt, count=count, atol=atol,
                    energy=E, J=J, max_delta=step.max_delta, errors=errors.tolist(), peaks=peaks.tolist(),
                    stopped=stopped, trace=trace), np.array(states)

    def analyze(self, row, states):
        from geometrodynamics.waves.vortex_return import Readout

        meter = Readout(self.model, self.modes)
        trace = []
        for sample, (y, v) in zip(row["trace"], states, strict=True):
            wave, detector, scalar, form, energy, static = meter.measure(y, v)
            total = scalar+form
            trace.append([*sample, wave/row["J"], detector/row["J"], scalar/total,
                          form/total, energy/row["energy"], static/row["energy"], total/energy-1])
        data = np.array(trace)
        row["trace"] = trace
        row["split_error"] = float(max(abs(data[:, -1])))
        row["summary"] = summarize(data) if not row["stopped"] else None
        return row


COLUMNS = ("t_over_T,equator_time,log_circle,log_sphere,log_tip,defect,C,M,axis,axis_rate,"
           "wave_over_J,detector_over_J,scalar_fraction,form_fraction,packet_ratio,"
           "static_lapse_ratio,split_error")


def returned(data):
    return (data[..., 10] >= .7) & (data[..., 11] <= .25) & (data[..., 12] >= .7)


def summarize(data):
    times = data[:, 0]
    first, second = [data[np.flatnonzero(times == k).item()] for k in (1, 2)]
    window = data[(times >= 1.75) & (times <= 2.25)]
    if len(window) < 40 or times[-1] != 2.25 or not np.all(np.diff(times) > 0):
        raise ValueError("incomplete or unordered return window")
    best = window[np.argmax(window[:, 10])]
    loaded = bool(first[11] >= .70 and first[13] >= .60)
    retained = bool(loaded and min(window[:, 11]) >= .5 and min(window[:, 13]) >= .5)
    return dict(first=first[10:16].tolist(), second=second[10:16].tolist(),
                best=best[10:16].tolist(), best_time=best[0], loaded=loaded,
                nominal=bool(returned(second)), returned=bool(np.any(returned(window))),
                retained=retained, min_detector=min(window[:, 11]), min_form=min(window[:, 13]))


def early_return(data):
    """Exploratory check before the contracting neck accelerates. Sampled defects only."""
    part = data[data[:, 0] <= 1.60]
    if data[-1, 0] < 1.60:
        return None
    window = part[part[:, 0] >= 1.25]
    events = window[returned(window)]
    at = window[np.flatnonzero(window[:, 0] == 1.5).item()]
    peak = window[np.argmax(window[:, 12])]
    return dict(mid=at[10:16].tolist(), best_fraction=peak[12], best_time=peak[0],
                count=len(events), start=None if not len(events) else events[0, 0],
                end=None if not len(events) else events[-1, 0],
                errors=np.abs(part[:, 5:10]).max(axis=0).tolist(),
                split_error=max(abs(part[:, 16])))


def accurate(row):
    energy, *local = row["errors"]
    return (not row["stopped"] and row["summary"] is not None
            and np.isfinite([energy, *local, row["split_error"]]).all()
            and energy < .02 and max(local) < 1e-6 and row["split_error"] < .005)


def classify(a, b):
    if not (accurate(a) and accurate(b)):
        return "UNRESOLVED"
    x, y = a["summary"], b["summary"]
    if any(x[k] != y[k] for k in ("nominal", "returned", "retained", "loaded")):
        return "UNRESOLVED"
    for t in ("first", "second"):
        if not np.all(np.abs(np.subtract(x[t], y[t])) < .03):
            return "UNRESOLVED"
    if a["size"] == 1e-6:
        return ("CONTROL_RETURN" if all(s["second"][0] >= .9 and s["second"][1] <= .05
                                        for s in (x, y)) else "CONTROL_FAILED")
    if not x["loaded"]:
        return "NOT_LOADED"
    if x["retained"]:
        return "RETENTION_CANDIDATE"
    if x["returned"]:
        return "RETURN_AT_2T" if x["nominal"] else "RETURN_IN_WINDOW"
    return "NEITHER"


def judge(rows, static):
    index = {}
    for r in rows:
        key = (r["size"], r["phase"], r["sign"])
        index.setdefault(key, []).append(r)
    launches = list(product((1e-6, .01), (0, 1), (1, -1)))
    if set(index) != set(launches):
        raise ValueError("incomplete launch set")
    if len(static) != 2 or {s["phase"] for s in static} != {0, 1}:
        raise ValueError("missing frozen control")
    labels = []
    for key in launches:
        pair = sorted(index[key], key=lambda r: r["n"])
        if len(pair) != 2 or pair[0]["n"] >= pair[1]["n"] or pair[0]["dt"] <= pair[1]["dt"]:
            raise ValueError("two distinct refinements required")
        labels.append(dict(size=key[0], phase=key[1], sign=key[2], outcome=classify(*pair)))
    frozen = all(s["wave"] >= .90 and s["detector"] <= .05 for s in static)
    verdict = "RESOLVED"
    if any(r["outcome"] == "UNRESOLVED" for r in labels):
        verdict = "UNRESOLVED"
    if not frozen or any(r["outcome"] == "CONTROL_FAILED" for r in labels):
        verdict = "CONTROL_FAILED"
    return dict(verdict_class=verdict, frozen_pass=bool(frozen), launches=labels)


def refine_tip(trial, row, states, dt):
    """Exploratory continuation from a saved full state just before rapid tip expansion."""
    from geometrodynamics.waves.vortex_return import Readout

    m, check = trial.model, trial.check
    meter = Readout(m, trial.modes)
    history = np.asarray(row["trace"])
    start = np.flatnonzero(history[:, 4] >= .13)[0]-1
    y, v = states[start]
    T = trial.modes.time
    t = history[start, 0]*T
    scale = 2*K*trial.modes.circle*row["energy"]
    step = Step(m, dt, iterations=32, atol=2e-9)
    errors = np.zeros(6)
    double = None
    samples = []
    previous = 0.
    for i in range(int(np.ceil(3/dt))+1):
        a, b = [(trial.interpolate@z[..., None])[..., 0] for z in (y, v)]
        radius = np.exp(m.tip[2]@y[2])
        circle = m.eq[1]@y[1]
        residual = [check.energy(a, b)/scale, *check.residual(a, b), m.axis(y), m.axis(v)]
        errors[:5] = np.maximum(errors[:5], np.abs(residual))
        hit = radius >= 2
        if i % 8 == 0 or hit:
            wave, detector, scalar, form, direct, _ = meter.measure(y, v)
            split = (scalar+form)/direct-1
            errors[-1] = max(errors[-1], abs(split))
            rate = radius*m.p["b"]*(m.tip[2]@v[2])/(m.p["lapse"]*np.exp(m.tip[0]@y[0]))
            samples.append([t/T, radius, rate, circle, wave/row["J"], detector/row["J"],
                            scalar/(scalar+form), direct/row["energy"], *residual, split])
        if hit:
            double = (t-dt*(radius-2)/(radius-previous))/T
            break
        previous = radius
        y, v = step.advance(y, v)
        t += dt
    return dict(n=m.n, phase=row["phase"], dt=dt, start=int(start), double=double,
                errors=errors.tolist(), trace=samples)


GRIDS = {"control": ((48, .038), (60, .026)), "position": ((80, .018), (96, .014)),
         "velocity": ((112, .012), (128, .010))}
TIP_COLUMNS = ("t_over_T,tip_over_b,tip_proper_rate,log_circle,wave_over_J,detector_over_J,"
               "scalar_fraction,packet_ratio,defect,C,M,axis,axis_rate,split_error")


def static_controls(modes):
    from geometrodynamics.waves.vortex_return import static_actions

    out = []
    for phase in (0, 1):
        wave, detector = static_actions(modes, phase*np.pi/2, 2*modes.time)
        out.append(dict(phase=phase, wave=wave, detector=detector))
    return out


def write(out, modes, rows, continuations, diagnostics):
    static = static_controls(modes)
    result = judge(rows, static)
    out.mkdir(exist_ok=True, parents=True)
    for r in rows+diagnostics:
        r.setdefault("failure", None)
        r["early"] = early_return(np.asarray(r["trace"]))
        name = "weak" if r["size"] < .01 else "packet"
        r["file"] = f'{name}_{r["n"]}_{r["phase"]}_{r["sign"]}.csv'
        np.savetxt(out/r["file"], r.pop("trace"), fmt="%.10g", delimiter=",",
                   header=COLUMNS, comments="")
    for c in continuations:
        c["file"] = f'tip_{c["n"]}.csv'
        np.savetxt(out/c["file"], c.pop("trace"), fmt="%.10g", delimiter=",",
                   header=TIP_COLUMNS, comments="")
    record = dict(result=result, T=modes.time, mass=modes.mass, static=static,
                  runs=rows, exploratory_tip=continuations, diagnostics=diagnostics)
    (out/"probe.json").write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")
    print(json.dumps(result, indent=2))


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_return_probe"))
    parser.add_argument("--extended", action="store_true", help="refine the rapid opening and save retries")
    args = parser.parse_args()
    p, modes = setup()
    rows, continuations, diagnostics = [], [], []
    for category, configs in GRIDS.items():
        weak = category == "control"
        size = 1e-6 if weak else .01
        phases = (0, 1) if weak else (int(category == "velocity"),)
        attempts = list(configs)
        if category == "velocity" and args.extended:
            attempts.append((100, .015))
        for j, (n, dt) in enumerate(attempts):
            s = ReturnTrial(p, modes, n, dt)
            for phase, sign in product(phases, (1, -1)):
                row, states = s.evolve(size, phase, sign, atol=1e-12 if weak else 3e-10)
                if args.extended and not weak and sign == -1 and j < 2:
                    continuations.append(refine_tip(s, row, states, (.0025, .0018)[j]))
                (rows if j < 2 else diagnostics).append(s.analyze(row, states))
    write(args.out, modes, rows, continuations, diagnostics)


if __name__ == "__main__":
    main()
