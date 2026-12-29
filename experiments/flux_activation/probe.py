"""Replay the registered static comparison and exploratory equal-energy follow-up."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from experiments.closure_ledger.vortex_packet_probe import setup
from .branch import Branch, floor, measure, reference, static
from .launch import TIMES, check, evolve, geometry

HERE = Path(__file__).resolve().parent


def spectrum(s):
    out = []
    for n in (60, 76, 96):
        z = static.radial_changes(s.fields, s.b, s.end, points=n)
        modes = sorted(z, key=abs)[:4]
        rates = np.sqrt(z.astype(complex))
        band = rates[abs(rates.imag) < 12]
        out.append(dict(n=n, near_zero=[[a.real, a.imag] for a in modes],
                        max_growth=max(band.real)))
    return out


def scan(ref):
    rows, stops = [], []
    for direction, steps in ((-1, 25), (1, 50)):
        s = ref
        for i in range(1, steps+1):
            b = ref.b+direction*i*.002
            try:
                s = Branch(ref, b, s)
                rows.append(measure(s))
            except ValueError as exc:
                stops.append(dict(b=b, reason=str(exc)))
                break
    # Try smaller steps at the lower end after the coarse failure.
    s = ref
    extra = []
    for b in [.098, .096, .094, .092]+[.092-j*.0001 for j in range(1, 21)]:
        try:
            s = Branch(ref, b, s)
            if b < .092:
                extra.append(measure(s))
        except ValueError as exc:
            stops.append(dict(b=b, reason=str(exc)))
            break
    rows = sorted(rows+[measure(ref)], key=lambda d: d["b"])
    return dict(samples=rows, smaller_steps=extra, stops=stops)


def resolve(ref, tol):
    base = measure(ref)

    def branch(b):
        return Branch(ref, b, ref, tol)

    def delta(b):
        return measure(branch(b))["period"]-base["period"]

    minimum = minimize_scalar(delta, bounds=(.098, .1), method='bounded',
                              options=dict(xatol=1e-10))
    if not minimum.success or minimum.fun >= 0:
        raise ValueError("period minimum not resolved")
    other = brentq(delta, .098, minimum.x, xtol=1e-12)
    points = {}
    for name, b in (("reference", ref.b), ("minimum", minimum.x), ("return", other)):
        s = branch(b)
        points[name] = dict(**measure(s), gap=s.wound-ref.wound, spectrum=spectrum(s))

    # Independent check of the first variation at three regular points.
    derivatives = []
    for b in (.098, .1, .102):
        exact = measure(branch(b))['slope']
        for step in (2.e-5, 1.e-5):
            a, c = [measure(branch(b+h)) for h in (-step, step)]
            slope = (c['F']-a['F'])/(c['period']-a['period'])
            derivatives.append(dict(b=b, step=step, predicted=exact, measured=slope))
    return dict(tip=ref.tip, tol=tol, original=base, points=points, derivatives=derivatives)


def packet(ref, b):
    s = Branch(ref, b, ref, 3e-10)
    # Use the original detector, with no retuning to this geometry.
    p = geometry(ref, s, setup()[1].mass)
    samples, motions = [], []
    for n in (96, 144):
        for f, sign in ((0, 1), (.5, 1), (2/3, -1), (2/3, 1), (.8, 1), (.9, 1)):
            samples.append(check(p, n, f, sign))
            if f in (0, .9, 2/3):
                times = TIMES[:7] if f == 2/3 else TIMES
                motions.append(evolve(p, n, f, sign, times))
    # Keep the original coarse results. Resolve the sharpest scalar
    # profile (only 10% kinetic energy left at the tip) separately.
    for n in (192, 256):
        samples.append(check(p, n, .9))
    return dict(auxiliary=measure(s), gap=s.wound-ref.wound, scale=p["scale"],
                lapse=p["lapse"], mass_vector=p["mass_vector"], samples=samples, motions=motions)


def run():
    ref = reference()
    fine = reference(1.5e-5, 3e-9)
    sweep = scan(ref)
    checks = [resolve(ref, 3e-8), resolve(fine, 3e-9)]
    return dict(parameters=dict(q2=ref.q2, Lambda=ref.Lambda, v=ref.v, mass=ref.mass,
                                lower_bound=floor(ref.q2, measure(ref)["period"])),
                sweep=sweep, checks=checks, packet=packet(fine, checks[1]["points"]["return"]["b"]))


if __name__ == '__main__':
    (HERE/'results.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
