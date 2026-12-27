"""Registered scalar and two-form launches. See docs/vortex_packet_protocol.md."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger.vortex_push_probe import background
from geometrodynamics.bulk.two_flux_evolution import Step
from geometrodynamics.waves.vortex_packet import K, Modes, Packet

SIZES = (.01, .1, 1e-6)
GRIDS = ((48, .038), (60, .026))
PUSH = .00512
STOP = .05
COLUMNS = ("t,log_circle,log_sphere,log_tip,detector_over_J,packet_energy_over_initial,"
           "slow_re,slow_im,fast_re,fast_im,relative_defect,C,M,axis,axis_rate")


def setup():
    p = background(.52)
    p["q2"] = .7*p["b"]**4
    modes = Modes(p, 56)
    p["mass_vector"] = modes.mass
    return p, modes


class Trial:
    def __init__(self, p, modes, n, max_dt):
        self.modes = modes
        self.model, self.check = Packet(p, n), Packet(p, n+14)
        self.count = int(np.ceil(modes.time/max_dt))
        self.dt = modes.time/self.count
        table = np.polynomial.chebyshev.chebvander(self.check.nodes, n)
        self.interpolate = np.stack([table@self.model.rows[int(o)][-1] for o in self.model.odd])

    def run(self, size, quadrature, sign, stop=STOP):
        m, check, modes = self.model, self.check, self.modes
        J, phase = size*m.p["b"]**3, quadrature*np.pi/2
        E, static_share = modes.static(J, phase, modes.time)
        scale = 2*K*modes.circle*E
        norm = m.energy(0*m.modes[0], m.modes[0])
        estimate = np.sqrt(-scale/norm)/m.freq[0]
        y, v = m.launch(modes, J, phase, sign)
        step = Step(m, self.dt, iterations=32 if m.n >= 96 else 24,
                    atol=2e-10 if m.n >= 96 else 1e-11)
        crossing = None
        trace = []
        errors = np.zeros(5)
        peaks = np.zeros(3)
        previous = 0.
        for i in range(self.count+1):
            t = i*self.dt
            circle = m.eq[1]@y[1]
            sphere = m.eq[2]@y[2]
            tip = m.tip[2]@y[2]
            peaks = np.maximum(peaks, np.abs([circle, sphere, tip]))
            if crossing is None and abs(circle) >= PUSH:
                crossing = self.dt*(i-1+(PUSH-previous)/(abs(circle)-previous))
            previous = abs(circle)
            stopped = bool(abs(circle) >= stop)
            a, b = [(self.interpolate@z[..., None])[..., 0] for z in (y, v)]
            C, M = check.residual(a, b)
            defect = check.energy(a, b)/scale
            residuals = [defect, C, M, m.axis(y), m.axis(v)]
            errors = np.maximum(errors, np.abs(residuals))
            if i % max(1, self.count//160) == 0 or stopped or i == self.count:
                slow, fast = m.amplitudes(y, v)
                share = m.detector(modes, y, v)/J
                relative = m.packet_terms(y, v).sum()/scale
                trace.append([t, circle, sphere, tip, share, relative, slow.real, slow.imag,
                              fast.real, fast.imag, *residuals])
            if stopped or i == self.count:
                break
            y, v = step.advance(y, v)
        return dict(n=m.n, dt=self.dt, size=size, quadrature=quadrature, sign=sign, J=J,
                    static_energy=E, static_share=static_share, slow_norm=norm, omega=m.freq.tolist(),
                    predicted=estimate, excursion=2*np.hypot(*trace[0][6:8]), launch=trace[0][6:10],
                    crossing=crossing, stopped=stopped, stop=stop, steps=i, time=t, share=share,
                    packet_ratio=relative, peaks=peaks.tolist(), errors=errors.tolist(),
                    final=trace[-1][6:10], max_delta=step.max_delta, trace=trace)


FINE_PHASE = ((80, .018), (92, .014))
LIMITS = (1.8e-5, 2e-5)
EXTENDED_PHASE = ((96, .013), (108, .011))


def grids(size, phase, extended=False):
    if phase and size in (.01, .1):
        return EXTENDED_PHASE if extended else FINE_PHASE
    return GRIDS


def accurate(row):
    energy, *local = row["errors"]
    return (np.isfinite(row["errors"]+row["peaks"]+row["launch"]+[row["share"], row["time"]]).all()
            and energy < .02 and max(local) < 1e-6)


def compare(a, b):
    if not (accurate(a) and accurate(b)) or a["stopped"] != b["stopped"]:
        return False
    if abs(a["share"]-b["share"]) >= .03:
        return False
    x, y = a["crossing"], b["crossing"]
    if x is None or y is None:
        return x is y
    return bool(x > 0 and y > 0 and abs(x/y-1) < .05)


def judge(runs, time):
    keyed = {(r["size"], r["quadrature"], r["sign"], r["n"]): r for r in runs}
    if len(runs) != 24 or len(keyed) != 24:
        raise ValueError("expected twelve distinct launches on two grids")
    slow, motion, control, resolved = True, True, True, True
    for size, phase, sign in product(SIZES, (0, 1), (1, -1)):
        pair = []
        for n, dt in grids(size, phase):
            row = keyed.get((size, phase, sign, n))
            if row is None or row["stop"] != STOP or row["dt"] > dt:
                raise ValueError("missing or mislabeled registered run")
            t = row["time"]
            if (not 0 < t <= time+1e-9 or (not row["stopped"] and abs(t-time) > 1e-9)
                    or row["stopped"] != (row["peaks"][0] >= STOP)
                    or (row["crossing"] is not None) != (row["peaks"][0] >= PUSH)
                    or (row["crossing"] is not None and not 0 < row["crossing"] <= t)):
                raise ValueError("inconsistent endpoint")
            pair.append(row)
            if size == 1e-6:
                control &= row["crossing"] is None and abs(row["share"]-row["static_share"]) < .05
            else:
                excursion = 2*np.hypot(*row["launch"][:2])
                slow &= bool(excursion > PUSH and abs(excursion/row["predicted"]-1) < .1)
                motion &= row["crossing"] is not None and row["crossing"] < time
        resolved &= compare(*pair)
    verdict = "EARLY_CIRCLE_CHANGE_WITH_WEAK_PACKET_EXCHANGE" if slow and motion and control else "PREDICTION_FAILED"
    return dict(verdict_class=verdict if resolved else "UNRESOLVED", resolved=bool(resolved),
                slow_scale=bool(slow), early_change=bool(motion), weak_control=bool(control))


def static_summary(p, modes):
    return dict(mass=modes.mass, omega=modes.omega, detector=modes.nu, circle=modes.circle,
                frequencies=modes.tone[:2].tolist(), imbalance=modes.imbalance,
                time=modes.time, static_errors=p["errors"], q2=p["q2"], b=p["b"], part=p["part"])


def write(folder, static, runs, extensions, diagnostics):
    result = judge(runs, static["time"])
    folder.mkdir(parents=True, exist_ok=True)
    for i, row in enumerate(runs+extensions):
        row["file"] = f"run_{i:02d}.csv"
        np.savetxt(folder/row["file"], row.pop("trace"), header=COLUMNS, delimiter=",",
                   comments="", fmt="%.10g")
    for row in diagnostics:
        row.pop("trace", None)
    data = dict(result=result, static=static, runs=runs, extensions=extensions, diagnostics=diagnostics)
    (folder/"probe.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    print(json.dumps(result, indent=2))


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_packet_probe"))
    parser.add_argument("--extended", action="store_true", help="also run the exploratory comparisons")
    args = parser.parse_args()
    p, modes = setup()
    trials = {}

    def run(config, size, phase, sign, stop=STOP):
        if config not in trials:
            trials[config] = Trial(p, modes, *config)
        return trials[config].run(size, phase, sign, stop)

    def series(sizes, extended=False):
        return [run(grid, size, phase, sign, .2 if extended else STOP)
                for size, phase, sign in product(sizes, (0, 1), (1, -1))
                for grid in grids(size, phase, extended)]

    rows = series(SIZES)
    extra, diagnostics = [], []
    if args.extended:
        extra = series((.01,), True)+series(LIMITS)
        # Retain the failed resolution attempts, excluded from the registered comparison.
        diagnostics = [run(grid, size, 1, sign) for grid in (*GRIDS, (56, .014), (68, .010))
                       for size, sign in product((.01, .1), (1, -1))]
        diagnostics += [run(GRIDS[0], .01, 1, sign, .2) for sign in (1, -1)]
    write(args.out, static_summary(p, modes), rows, extra, diagnostics)


if __name__ == "__main__":
    main()
