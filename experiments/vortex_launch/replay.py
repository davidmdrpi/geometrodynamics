"""Time refinement of the original numerical launches. No continuum evolution claim."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from experiments.closure_ledger import vortex_closed_probe as closed
from experiments.vortex_enclosure import run as late
from geometrodynamics.bulk.neck_opening import Radau5

from .compare import profiles

HERE = Path(__file__).resolve().parent
opening = closed.FOCUS.opening


class Damped(Radau5):
    """Apply a high frequency correction using the nonlinear acceleration and jerk."""

    def __init__(self, model, h):
        super().__init__(model, h)
        identity = np.eye(len(model.matrix))
        tau = .65*h
        L = model.matrix*tau**2
        B = np.linalg.solve(identity-L, -L)
        self.correction = ((2*identity-np.linalg.matrix_power(B, 6))
                           @np.linalg.matrix_power(B, 5)@(identity-B))*tau**2

    def advance(self, y, v):
        y, v = super().advance(y, v)
        a = self.model.rhs(y, v)
        jerk = self.model.rhs(y+1j*1.e-20*v, v+1j*1.e-20*a).imag*1.e20
        return tuple(z+(self.correction@f.ravel()).reshape(z.shape) for z, f in ((y, a), (v, jerk)))


def gain(values, h, duration, damped=False):
    """Larger of both time roots on each linearized spatial eigenvector."""
    roots = np.sqrt(values.astype(complex))
    z = h*np.r_[roots, -roots]
    r = (1+.4*z+.05*z**2)/(1-.6*z+.15*z**2-z**3/60)
    if damped:
        b = -(.65*z)**2
        r *= (1-(b/(1+b))**6)**2
    j = np.argmax(abs(r))
    return dict(h=h, rate=float(z[j].real/h), frequency=float(abs(z[j].imag/h)),
                log10_gain=float(np.log10(abs(r[j]))*duration/h))


def sampled_initial(model):
    ell, y, v, _ = profiles(json.loads((HERE/"data.json").read_text()), int(model.n == 128))
    return CubicSpline(ell, np.array([y, v]), axis=-1)(model.ell)


def projected_initial(model):
    y, v = sampled_initial(model)
    rates = v[6:]*np.exp([y[1]+3*y[2], y[1]-3*y[2]])
    y[:3] = 0.
    v[6:] = 0.
    return model.balance(y, rates, -v, -1)


def replay(p, modes, n, method):
    if method not in ("plain", "damped", "sampled", "projected") or n not in (96, 128):
        raise ValueError("unknown launch control")
    a, b, d = opening.GRIDS[n]
    m, seed = closed.FOCUS.reconstruct(p, modes, n, grid=(a, b/2, d/2),
                                       stepper=Radau5 if method == "plain" else Damped,
                                       initial={"sampled": sampled_initial, "projected": projected_initial}.get(method))
    return closed.transfer(m, seed)


def transfer(p, record, degree):
    # Only b/16 is needed to reproduce #445's choice of clock.
    state, residual, adjustment = closed.fit(record, degree)
    m = closed.MovingDisk(p, state, record["clock"])

    def event(t, x):
        return x.reshape(state.shape)[0, 2, 0]-np.log(m.b/16)
    event.terminal = True
    event.direction = -1
    sol = solve_ivp(lambda t, x: m.rhs(x.reshape(state.shape)).ravel(), (0., 4.),
                    state.ravel(), method="DOP853", events=event, first_step=.05,
                    max_step=.05, rtol=1.e-9, atol=1.e-50)
    if sol.status != 1:
        raise ArithmeticError("missed b/16 normalization")
    scale = -1/sol.y_events[0][0].reshape(state.shape)[1, 2, 0]
    data = closed.handoff.centre(*m.normalize(state, scale))
    return dict(degree=degree, data=data, residual=residual, adjustment=adjustment)


def misses(group, data):
    names = ("s", "w", "r", "chi", "A", "G", "phi", "Pi",
             "vs", "vw", "sum", "vchi", "vA", "vG", "vphi", "vPi")
    out = {}
    for k, ((a, b), (c, d)) in enumerate(zip(late.hull(group), late.box(data), strict=True)):
        if c < a or b < d:
            name = ("N", "R", "T")[k] if k < 3 else f"{names[(k-9)//5]}_{(k-9)%5}"
            out[name] = float(max(a-c, d-b))
    return out


def check(binary, p, modes, phase, record):
    n = (96, 128)[phase]
    ref = [r for r in json.loads(late.SOURCE.read_text())["runs"] if r["n"] in late.GRIDS[phase]]
    fresh = [dict(n=n, **transfer(p, record, d)) for d in (4, 6)]
    for item in fresh:
        item["misses"] = misses(ref, item["data"])
    model = opening.ReturnTrial(p, modes, n, opening.GRIDS[n][0]).model
    parent, cont = opening.checkpoint(n)
    count = parent["count"]
    tick = int(np.rint(np.linspace(0, 9*count//4, 361)[cont["start"]]))
    duration = tick/count*modes.time
    base = opening.GRIDS[n][1]
    gains = [gain(model.values, duration/np.ceil(duration/step), duration, damped)
             for step, damped in ((base, False), (base/2, False), (base/2, True))]
    wider = [late.verify(binary, ref+fresh, phase, power) for power in (5, 6)]
    return dict(phase=phase, duration=duration, gains=gains, fits=fresh, expanded=wider)


def controls(binary, p, modes, phase):
    """Additional sampling controls. Include all the original and refined fits."""
    n = (96, 128)[phase]
    original = [r for r in json.loads(late.SOURCE.read_text())["runs"] if r["n"] in late.GRIDS[phase]]
    first = json.loads((HERE/"replay.json").read_text())[phase]["fits"]
    m = opening.ReturnTrial(p, modes, n, opening.GRIDS[n][0]).model
    reference = m.launch(modes, .01*p["b"]**3, phase*np.pi/2, -1)
    diagnostics = {}
    for name, initial in (("sampled", sampled_initial), ("projected", projected_initial)):
        state = initial(m)
        diagnostics[name] = dict(initial_residual=m.residual(*state).tolist(),
                                 discrepancy=np.max(abs(np.asarray(state)-reference), axis=(1, 2)).tolist())
    records = ["p"] if phase else ["s", "p"]
    group = original+first
    for prefix in records:
        record = json.loads((HERE/f"{prefix}{n}.json").read_text())
        fits = [dict(n=n, **transfer(p, record, d)) for d in (4, 6)]
        diagnostics["projected" if prefix == "p" else "sampled"]["misses"] = [
            misses(original+first, f["data"]) for f in fits]
        group += fits
    return dict(phase=phase, diagnostics=diagnostics,
                combined=[late.verify(binary, group, phase, power) for power in (5, 6)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--controls", action="store_true")
    source.add_argument("--from-launch", choices=("plain", "damped", "sampled", "projected"))
    parser.add_argument("--phase", type=int, choices=(0, 1))
    args = parser.parse_args()
    p, modes = opening.setup()
    with TemporaryDirectory() as tmp:
        binary = late.build(tmp)
        result = []
        for phase, n in enumerate((96, 128)):
            if args.phase is not None and args.phase != phase:
                continue
            if args.controls:
                result.append(controls(binary, p, modes, phase))
                continue
            record = (replay(p, modes, n, args.from_launch) if args.from_launch
                      else json.loads((HERE/f"b{n}.json").read_text()))
            result.append(check(binary, p, modes, phase, record))
        print(json.dumps(result, indent=2, allow_nan=False))
