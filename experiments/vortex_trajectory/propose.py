"""Untrusted cosine and Chebyshev proposals. All input is rechecked in C++."""
import json
from pathlib import Path

import numpy as np
from scipy.fft import dct
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp

from experiments.vortex_background.reference import space
from experiments.vortex_launch import compare
from geometrodynamics.waves.vortex_energy import Coordinate, Samples, change, source

HERE = Path(__file__).resolve().parent
DATA = json.loads((compare.HERE/"data.json").read_text())


def propose(phase, n=168, order=104):
    ell, y0, v0, info = compare.profiles(DATA, phase, 16384)
    speed = float(info["speed"])
    p = space()
    m = n+48
    theta = (np.arange(m)+.5)*np.pi/(2*m)
    coord = Coordinate(p)
    omega = coord.speed
    g = Samples(p, coord, theta)
    freq = 2*np.arange(n)+np.array([[0], [1]])
    parity = np.array(g.odd, int)
    arg = theta[:, None]*freq[:, None, :]
    T = np.cos(arg)
    inv = np.cos(arg.real).transpose(0, 2, 1)*2/m
    inv[0, 0] *= .5
    D = -np.sin(arg)*(omega*freq[:, None, :])
    DD = -T*(omega*freq[:, None, :])**2
    l, w = g.r, g.w
    drift = np.array([0*w, 2*(w+3*l), w+3*l, w+3*l, 3*(w+l), 3*(w+l), w+3*l, w-3*l])
    waves = np.array([DD[j]+drift[i, :, None]*D[j]
                      for i, j in enumerate(parity)])
    T, D, inv = T[parity], D[parity], inv[parity]
    def apply(A, x):
        return (A@x[..., None])[..., 0]

    def rhs(time, state):
        y, v = state.reshape(2, 8, n)
        force = np.array(source(g, apply(T, y), apply(D, y), apply(T, v)))
        acc = apply(inv, (force+apply(waves, y)).real)
        acc[0, 0] -= (acc[0]-acc[1]).sum()
        return np.stack((v, acc)).ravel()

    q, v = CubicSpline(ell, np.array([y0, v0]), axis=-1)(g.ell)
    fw = np.array(DATA["launches"][phase]["slow"][1], float)
    u = v[1]/speed-fw@np.cos(np.outer(np.arange(len(fw))*np.pi/p["end"], g.ell))
    u = inv[1]@u
    q, v = apply(inv, q), apply(inv, v)
    v[0, 0] -= (v[0]-v[1]).sum()
    z = np.array([change(q), change(v)]).ravel()
    k = 160
    times = (1-np.cos(np.pi*np.arange(k+1)/k))/4
    sol = solve_ivp(rhs, (0., .5), z, t_eval=times, method="DOP853",
                    rtol=1.e-13, atol=2.e-18, max_step=.002)
    if not sol.success:
        raise RuntimeError(sol.message)
    y = np.array([rhs(0., z)[8*n:] for z in sol.y.T[::-1]]).T.reshape(8, n, k+1)
    coeff = dct(y, type=1, axis=2)/k
    coeff[:, :, 0] *= .5
    for initial_data in (v, q):
        coeff = np.polynomial.chebyshev.chebint(coeff[:, :, :order-1], axis=2, scl=.25)
        coeff[:, :, 0] += change(initial_data)-coeff@((-1.)**np.arange(order))
        order += 1
    return speed, q[2], u, coeff


def encode(phase):
    speed, psi, u, coeff = propose(phase)
    _, n, k = coeff.shape
    return f"{n} {k} {speed}\n"+" ".join(
        map(str, np.r_[psi, u, coeff.ravel()].tolist()))+"\n"
