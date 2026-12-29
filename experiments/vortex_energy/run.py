"""Whole-space test with the original action and slow direction."""
import argparse
import json

import numpy as np
from scipy.fft import dct
from scipy.integrate import DOP853
from scipy.interpolate import CubicSpline
from scipy.linalg import block_diag, eigvals

from experiments.closure_ledger.vortex_packet_probe import setup
from experiments.vortex_launch import replay
from geometrodynamics.waves.vortex_energy import Galerkin, K, Packet, Samples, apply, change


def initial(solver, phase, modes=None, *, omit=None):
    if modes is not None and omit is not None:
        raise ValueError("omission controls require the Fourier launch")
    n = solver.n
    m = 4*n
    theta = (np.arange(m)+.5)*np.pi/(2*m)
    points = solver.coord.ell(theta)
    if modes is not None:
        # Re-evaluate the original launch polynomial, keeping its original degree.
        p = solver.p
        g = Packet(p, (96, 128)[phase])
        state = g.launch(modes, .01*p["b"]**3, phase*np.pi/2, -1)
        u = 2*(np.arcsinh(points/p["b"])/np.arcsinh(p["end"]/p["b"]))**2-1
        table = np.polynomial.chebyshev.chebvander(u, g.n)
        data = apply(np.stack([table@g.rows[int(o)][-1] for o in g.odd]), np.array(state))
        T = solver.coord.basis(theta, n)[0]
        inverse = T.transpose(0, 2, 1)*2/m
        inverse[~np.array(g.odd), 0] *= .5
        return change(apply(inverse, data))
    ell, y, v, _ = replay.profiles(json.loads((replay.HERE/"data.json").read_text()), phase, omit=omit)
    data = CubicSpline(ell, np.array([y, v]), axis=-1)(points)
    out = []
    for j, odd in enumerate(solver.grid.odd):
        z = data[:, j]
        reflected = (-1 if odd else 1)*z[:, ::-1]
        coeff = dct(np.concatenate([z, reflected], axis=-1))[:, int(odd):2*n:2]/(2*m)
        if not odd:
            coeff[:, 0] *= .5
        out.append(coeff)
    return change(np.stack(out, axis=1))


def spectrum(a):
    size = 8*a.n
    columns = (1.e-24j*np.eye(size)).reshape(-1, 8, a.n)
    L = np.stack([a.rhs(y, 0*y).imag.ravel() for y in columns]).T/1.e-24
    raw = np.sqrt(eigvals(L).astype(complex))
    viscous = eigvals(np.block([[0*L, np.eye(size)], [L, -block_diag(*a.drag)]]))

    def info(values, count):
        z = values[values.real.argmax()]
        slow = values[np.argsort(abs(values))[:count]]
        return dict(growth=float(z.real), frequency=float(abs(z.imag)),
                    slow=sorted(abs(slow.imag).tolist()), slow_real=float(max(abs(slow.real))))
    return dict(n=a.n, sine=a.sine, damping=a.damping, plain=info(raw, 2), damped=info(viscous, 4))


def monitor(a, modes, phase):
    g, T = Samples.monitor(a)
    energy, _ = modes.static(.01*a.p["b"]**3, phase*np.pi/2, modes.time)
    scale = 2*K*modes.circle*energy

    def errors(y, v):
        q, u = change(apply(T, np.array([y, v])), -1)
        ham, mom = g.rhs(q, u, True)
        C, M = np.max(np.abs([ham, mom]), axis=1)*a.p["b"]**2
        direct = -2*g.integral@(np.exp(q[1]+3*q[2]-q[0])*ham)/scale
        return np.abs([g.energy(q, u)/scale, C, M, a.axis(y), a.axis(v), direct])
    return errors


def run(a, modes, phase, step, verbose=False, original=False):
    state = initial(a, phase, modes if original else None)
    errors = monitor(a, modes, phase)

    def rhs(t, vec):
        y, v = vec.reshape(state.shape)
        return np.stack([v, a.rhs(y, v)]).ravel()

    solver = DOP853(rhs, 0., state.ravel(), 39., max_step=step, atol=1.e-13, rtol=1.e-9)
    maxima = errors(*state)
    first = None if replay.opening.accurate(maxima) else 0.
    peak = 1.
    i = 0
    while solver.status == "running":
        solver.step()
        if solver.status == "failed":
            raise ArithmeticError("step failure")
        i += 1
        y, v = solver.y.reshape(state.shape)
        crossing = peak > 6 and y[2].sum() <= np.log(6)
        if crossing:
            from scipy.optimize import brentq
            dense = solver.dense_output()
            t = brentq(lambda t: dense(t).reshape(state.shape)[0, 2].sum()-np.log(6),
                       solver.t_old, solver.t)
            y, v = dense(t).reshape(state.shape)
        else:
            t = solver.t
        peak = max(peak, np.exp(y[2].sum()))
        maxima = np.maximum(maxima, errors(y, v))
        if not np.isfinite(maxima).all():
            raise ArithmeticError("nonfinite diagnostic")
        if first is None and not replay.opening.accurate(maxima):
            first = t
        if verbose and i % 500 == 0:
            print(t, peak, maxima, flush=True)
        if crossing and v[2].sum() < 0:
            out = dict(n=a.n, phase=phase, sine=a.sine, original=original, damping=a.damping,
                       cap=step, steps=i, peak=peak, time=t,
                       maxima=maxima.tolist(), first_failure=first)
            return out, dict(t=t, y=y, v=v, err=maxima)
    raise ArithmeticError("missed 6b")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", type=int, choices=[0, 1])
    parser.add_argument("--step", type=float, default=.012)
    parser.add_argument("--n", type=int)
    parser.add_argument("--damping", type=float, default=5.)
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--sine", action="store_true")
    parser.add_argument("--original", action="store_true")
    opts = parser.parse_args()
    p, modes = setup()
    if opts.phase is None:
        results = [spectrum(Galerkin(p, n, damping=opts.damping, sine=opts.sine)) for n in (64, 96, 128)]
    else:
        a = Galerkin(p, opts.n or (96, 128)[opts.phase], damping=opts.damping, sine=opts.sine)
        results, seed = run(a, modes, opts.phase, opts.step, opts.verbose, opts.original)
    print(json.dumps(results, indent=2, allow_nan=False))
