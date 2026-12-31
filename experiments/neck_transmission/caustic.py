"""First circle zero of the initially parallel radial pencil of #460."""
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.interpolate import CubicSpline, make_interp_spline

from experiments.affine_neck.rays import along
from geometrodynamics.waves.vortex_energy import change

TIMES = np.sort(np.r_[np.arange(12, 71, 2)/100., .546191])


def first(s, r, w, h):
    if s[0] > -.5 or s[-1] < 1:
        raise ValueError("incomplete affine interval")
    orbit = make_interp_spline(s, np.c_[r, w], k=5)
    a = orbit(s, 2)[:, 0]/r
    tides = CubicSpline(s, np.c_[a, -h-3*a])

    def rhs(x, z):
        u, v = tides(x)
        return [*z[4:], u*z[0], v*z[1], u*z[2], v*z[3]]

    def zero(x, z):
        return z[1]

    zero.terminal = True
    initial = np.r_[1., 1., orbit(-.5), 0., 0., orbit(-.5, 1)]
    sol = solve_ivp(rhs, (-.5, 1.), initial, method="DOP853", events=zero,
                    rtol=2e-10, atol=2e-12, max_step=.005)
    if sol.status != 1 or sol.y[0].min() <= 0:
        raise ValueError("missing circle zero or earlier sphere zero")
    error = abs(sol.y[2:4].T-orbit(sol.t)).max()
    return [float(sol.t[-1]), float(error), float(sol.y[0].min())]


def series(modes):
    t = np.arange(len(modes))*.001
    rate = np.exp(change(modes[:, 0], -1)[:, 0].sum(axis=-1))
    clock = cumulative_simpson(rate, x=t, initial=0)
    centres = CubicSpline(clock, t, extrapolate=False)(TIMES)
    rows = []
    for centre in centres:
        keep = abs(t-centre) <= .245
        rows.append(first(*along(t[keep], modes[keep], centre)))
    return np.array(rows)
