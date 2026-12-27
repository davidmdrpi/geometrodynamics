"""Protocol in docs/vortex_push_protocol.md."""

import numpy as np

from experiments.closure_ledger import second_flux_vortex_probe as static
from geometrodynamics.bulk.vortex_evolution import Vortex


def background(part, case="first", tip=3e-5, tol=3e-8):
    b, q, mass = static.CASES[case]
    near = static.Space(b, q, .8, mass, tip=tip)
    sol = static.Space(b, q, part, mass, near, tip=tip, tol=tol)

    def fields(ell):
        f = sol.fields(ell)
        W, R, N = f["W"], f["R"], f["N"]
        f["ddW"] = (-W*((f["Lambda"]+f["U"])/2-f["H"]**2/4+3*f["B"]**2/4)
                    - f["g"]**2/W - f["dW"]*(f["dN"]/N+3*f["dR"]/R))
        return f

    return dict(b=b, end=sol.end, lapse=sol.lapse, mass=sol.mass, vev=sol.v, fields=fields,
                errors=sol.errors(), part=part)


def signs(m):
    zero = np.zeros_like(m.modes[0])
    a = 1e-5
    k, spatial, defects = [], [], []
    for mode, omega in zip(m.modes, m.freq):
        k.append(m.energy(zero, mode))
        spatial.append(sum(m.energy(s*a*mode, zero) for s in (-1, 1))/(2*a*a*omega**2))
        C = m.rhs(1j*1e-25*mode, zero, True)[0].imag/1e-25
        defects.append([max(abs(C))*m.p["b"]**2, m.residual(zero, mode)[1], abs(m.axis(mode))])
    cross = (m.energy(zero, m.modes.sum(axis=0))-sum(k))/2
    return dict(n=m.n, omega=m.freq.tolist(), kinetic=k, spatial=spatial,
                cross=cross, linear_constraints=defects)


def compare(case, part):
    p = background(part, case)
    roots = static.radial_changes(p["fields"], p["b"], p["end"], points=76)
    roots = sorted(roots[abs(roots) > 1e-6], key=abs)[:2]
    if len(roots) != 2 or any(r.real >= 0 or abs(r.imag) > 1e-9 for r in roots):
        raise ValueError("unresolved comparison spectrum")
    reference = np.sqrt(-np.array(roots).real)
    rows = [signs(Vortex(p, n)) for n in (48, 64)]
    return dict(case=case, part=part, static_errors=p["errors"], reference=reference.tolist(),
                grids=rows, passed=linear_pass(rows, reference))


def linear_pass(rows, reference):
    return [r["n"] for r in rows] == [48, 64] and all(
        row["kinetic"][0] < 0 < row["kinetic"][1]
        and max(abs(np.array(row["omega"])/reference-1)) < .01
        and max(abs(np.array(row["spatial"])/row["kinetic"]-1)) < .01 for row in rows)


def resonance():
    from scipy.optimize import brentq

    def detuning(part):
        w = Vortex(background(part), 56).freq
        return w[1]/w[0]-2

    return brentq(detuning, .515, .520, xtol=2e-9)


class Screen:
    """Evolve both time orientations. Only the initial slice is corrected."""

    def __init__(self, p, n, model=Vortex):
        self.m = model(p, n)
        self.check = model(p, n+14)
        table = np.polynomial.chebyshev.chebvander(self.check.nodes, n)
        self.interpolate = np.stack([table@self.m.rows[int(o)][-1] for o in self.m.odd])

    def run(self, d, sign, steps, periods=8):
        from geometrodynamics.bulk.two_flux_evolution import Step

        m, check = self.m, self.check
        count = int(np.ceil(periods*steps*m.freq[1]/m.freq[0]))
        duration = periods*2*np.pi/m.freq[0]
        step = Step(m, duration/count, iterations=18, atol=d*2e-8)
        y, v = m.initial(d/2, sign)
        energy = m.energies(y, v)[0]
        initial = abs(m.amplitudes(y, v))
        circle = np.expm1(m.eq[1]@y[1])
        peak = np.ones(2)
        errors = np.zeros(5)
        trace = []
        for i in range(count+1):
            gains = abs(m.amplitudes(y, v))/initial
            peak = np.maximum(peak, gains)
            hit = bool(max(peak) >= 2)
            if hit or i == count or i % max(count//128, 1) == 0:
                q, u = [(self.interpolate@z[..., None])[..., 0] for z in (y, v)]
                defect = check.energy(q, u)/energy
                errors = np.maximum(errors, np.abs([*check.residual(q, u), m.axis(y), m.axis(v), defect]))
                trace.append([i*periods/count, *gains, m.eq[1]@y[1], defect])
            if hit or i == count:
                break
            y, v = step.advance(y, v)
        ok = bool(max(errors[:4]) < 1e-7 and errors[4] < .02)
        return dict(part=m.p["part"], omega=m.freq.tolist(), n=m.n, d=d, circle=circle,
                    sign=sign, steps_per_fast=steps, planned_periods=periods, dt=duration/count,
                    steps=i, initial=initial.tolist(), kinetic=energy, peak=peak.tolist(),
                    final=gains.tolist(), periods=i*periods/count, max_delta=step.max_delta,
                    errors=errors.tolist(), resolved=ok, doubled=hit, trace=trace)


CASES = {"narrow neck": .520, "first": .520, "wide neck": .520,
         "more flux": .352, "heavier field": .490, "heaviest field": .477}


def scan(measure):
    """True means doubling, False means pass, None means unresolved."""
    low, high = None, None

    def stopped(d):
        checked = low is not None and measure(low, True) is False
        measure(d, True)
        return dict(low=low, high=None, unresolved=d, confirmed=checked)

    for k in range(11):
        d = 2e-5*2**k
        hit = measure(d, False)
        if hit is None:
            return stopped(d)
        if hit:
            high = d
            break
        low = d
    if low is None:
        while high/2 >= 1e-7:
            hit = measure(high/2, False)
            if hit is None:
                return stopped(high/2)
            if hit:
                high /= 2
            else:
                low = high/2
                break
    if low is None or high is None:
        return dict(low=low, high=high, confirmed=False)
    for _ in range(2):
        mid = (low+high)/2
        hit = measure(mid, False)
        if hit is None:
            return stopped(mid)
        if hit:
            high = mid
        else:
            low = mid
    lower_hit = measure(low, True)
    upper_hit = measure(high, True)
    return dict(low=low, high=high, confirmed=lower_hit is False and upper_hit is True)


def classify(pair):
    for row in pair:
        if (not row["resolved"] or max(row["errors"][:4]) >= 1e-7 or row["errors"][4] >= .02
                or not np.isfinite(row["errors"]+row["peak"]).all()):
            return None
    return any(max(row["peak"]) >= 2 for row in pair)


def sweep(part, runs):
    p = background(part)
    screens = {}

    def measure(d, fine):
        n = 56 if fine else 44
        if n not in screens:
            screens[n] = Screen(p, n)
        pair = [screens[n].run(d, sign, 144 if fine else 72) for sign in (1, -1)]
        runs.extend(pair)
        return classify(pair)

    return scan(measure)


def controls():
    from geometrodynamics.bulk.two_flux_evolution import Radial, RESONANCE, DETUNED, tf
    for q in (RESONANCE, DETUNED):
        p = dict(tf.static_space(.1, q), part=None)
        for n, steps in ((44, 96), (56, 144)):
            row = Screen(p, n, Radial).run(2e-5, 1, steps)
            row["pure_q"] = q
            yield row


def coupling(m, epsilon=1e-4):
    """Exploratory 2:1 coefficient from the quadratic force at equilibrium."""
    a, b = m.modes
    w, f = m.freq
    zero = np.zeros_like(a)
    ratio = w/f*np.sqrt(-m.energy(zero, a)/m.energy(zero, b))

    def quadratic(y, v):
        plus = m.rhs(epsilon*y, epsilon*v)
        minus = m.rhs(-epsilon*y, -epsilon*v)
        return m.project@(plus+minus).real.ravel()/(2*epsilon**2)

    # exp(i omega t) convention. Pick out A^2 and conjugate(A) B.
    ss = quadratic(a, 1j*w*a)
    sl = (quadratic(a+b, 1j*(f*b-w*a))-quadratic(a-b, -1j*(w*a+f*b)))/2
    rates = np.array([ratio*sl[0]/(2*w), -ss[1]/(2*f*ratio)])
    return dict(epsilon=epsilon, n=m.n, ratio=ratio, rates=rates.tolist(),
                predicted_d=(w/(16*np.pi*rates)).tolist())


def judge(linear, runs, part):
    """Reconstruct the search, requiring both phases and the refinement trials."""
    if {r["case"]: r["part"] for r in linear} != CASES or len(linear) != len(CASES):
        raise ValueError("incomplete linear sample")
    if not .515 < part < .520:
        raise ValueError("invalid resonance location")
    index = {(r["part"], r["n"], r["d"], r["sign"]): r for r in runs}
    if len(index) != len(runs):
        raise ValueError("duplicate launch")
    def bracket(value):
        def measure(d, fine):
            pair = []
            for sign in (1, -1):
                row = index.pop((value, 56 if fine else 44, d, sign), None)
                if row is None:
                    raise ValueError("missing launch")
                doubled = max(row["peak"]) >= 2
                if (doubled != row["doubled"] or not 0 < row["periods"] <= 8
                        or (not doubled and row["periods"] != 8)
                        or row["steps_per_fast"] < (144 if fine else 72)
                        or (value == part and abs(row["omega"][1]/row["omega"][0]-2) > .0001)):
                    raise ValueError("inconsistent measurement")
                pair.append(row)
            return classify(pair)
        return scan(measure)

    fixed, tuned = bracket(.520), bracket(part)
    if index:
        raise ValueError("unexpected launches")
    verdict = "UNRESOLVED"
    if fixed["confirmed"] and tuned["confirmed"]:
        signs_ok = all(linear_pass(r["grids"], r["reference"]) for r in linear)
        if not signs_ok or fixed["low"] < .00002:
            verdict = "PREDICTION_FAILED"
        elif tuned["high"] is not None and tuned["high"] <= fixed["low"]:
            verdict = "OPPOSITE_SIGNS_SMALLER_RESONANT_TOLERANCE"
        elif fixed["high"] is not None and fixed["high"] <= tuned["low"]:
            verdict = "PREDICTION_FAILED"
    return dict(verdict_class=verdict, fixed=fixed, resonant=tuned)


def write(out, linear, runs, part, pure, rates, retries):
    import json

    result = judge(linear, runs, part)
    out.mkdir(exist_ok=True, parents=True)
    for i, row in enumerate(runs+pure+retries):
        row["file"] = f"run_{i:02d}.csv"
        np.savetxt(out/row["file"], row.pop("trace"), fmt="%.10g", delimiter=",", comments="",
                   header="slow_periods,slow_gain,fast_gain,log_circle,relative_energy_defect")
    data = dict(result=result, resonance=part, linear=linear, runs=runs, controls=pure, coupling=rates,
                retries=retries)
    (out/"probe.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    print(json.dumps(result, indent=2))


def main():
    import argparse
    from pathlib import Path
    from geometrodynamics.bulk.two_flux_evolution import Radial, RESONANCE, tf

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_push_probe"))
    args = parser.parse_args()
    linear = [compare(name, d) for name, d in CASES.items()]
    part = resonance()
    runs = []
    for value in (.520, part):
        sweep(value, runs)
    rates = []
    for kind, model, p in [("pure", Radial, tf.static_space(.1, RESONANCE)),
                           ("vortex", Vortex, background(part))]:
        for n in (44, 56):
            m = model(p, n)
            for eps in (1e-4, 2e-5):
                rates.append(dict(kind=kind, **coupling(m, eps)))
    retries = []
    for row in runs:
        if not row["resolved"] and row["n"] == 44 and row["sign"] == 1:
            s = Screen(background(row["part"]), 44)
            retries.extend(s.run(row["d"], 1, count) for count in (120, 192, 288))
    write(args.out, linear, runs, part, list(controls()), rates, retries)


if __name__ == "__main__":
    main()
