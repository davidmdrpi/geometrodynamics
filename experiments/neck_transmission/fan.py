"""Great-circle null scattering in the signed meridian, with t as clock."""
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import minimize_scalar

from experiments.incoming_neck.launch import space

EDGE = .30
Q = np.arange(48000, 52001)/50000


@lru_cache(None)
def reference():
    p, coord = space()
    x = np.arange(3201)*.0001
    f = p["fields"](coord.ell(x*coord.speed))
    curve = CubicSpline(x, np.log(f["N"]/f["R"]), bc_type=((1, 0.), "not-a-knot"))
    maximum = minimize_scalar(lambda y: -curve(y), bounds=(0., EDGE), method="bounded",
                              options={"xatol": 1e-12})
    return curve, float(maximum.x), float(np.exp(-maximum.fun))


def stages(modes, sub):
    """Tabulate log F, ∂t log F over short time slabs, then spline in |x|."""
    curve = reference()[0]
    dx = .0005/sub
    x = np.arange(round(.304/dx)+1)*dx
    _, coord = space()
    basis = np.cos(2*coord.speed*np.outer(np.arange(modes.shape[-1]), x))
    for start in range(0, len(modes)-1, 32):
        knots = modes[start:start+33]@basis
        knots[:, 0] += curve(x)
        y, v = knots[:, 0], knots[:, 1]
        poly = CubicHermiteSpline(np.arange(len(y))*.001, y, v)
        t = np.arange((len(y)-1)*2*sub+1)*(.0005/sub)
        fields = np.stack([poly(t), poly(t, 1)])
        spline = CubicSpline(x, fields, axis=-1, bc_type=("clamped", "not-a-knot"))
        c = spline.c.transpose(0, 2, 3, 1)
        for i in range(0, len(t)-1, 2):
            yield dx, c[:, :, i:i+3]


def sample(x, dx, coeff):
    u = np.abs(x)
    j = (u/dx).astype(int)
    z = u-j*dx
    a, b, c, d = coeff[0, 0, j], coeff[1, 0, j], coeff[2, 0, j], coeff[3, 0, j]
    f = ((a*z+b)*z+c)*z+d
    fx = ((3*a*z+2*b)*z+c)*np.sign(x)
    ft = ((coeff[0, 1, j]*z+coeff[1, 1, j])*z+coeff[2, 1, j])*z+coeff[3, 1, j]
    return np.exp(2*f), fx, ft


def rhs(state, dx, coeff):
    x, p = state[:2]
    g, fx, ft = sample(x, dx, coeff)
    h = np.sqrt(p*p+g)
    return np.array([p/h, -g*fx/h, g/h, g*ft/h**2])


def trace(modes, sub, q=Q, edge=EDGE):
    """Columns: side, exit time, first crossing, angle swept, energy ratio, max error.

    Missing event times are −1. Angle and energy for undecided rays use the
    final sample. Interpolate an outward hit between adjacent RK4 endpoints.
    """
    curve, _, peak = reference()
    h0 = peak/q
    state = np.zeros((4, len(q)))
    state[0] = edge
    state[1] = -np.sqrt(h0*h0-np.exp(2*curve(edge)))
    result = np.zeros((len(q), 6))
    result[:, 1:3] = -1
    active = np.arange(len(q))
    dt = .001/sub
    for i, (dx, c) in enumerate(stages(modes, sub)):
        a = rhs(state, dx, c[:, :, 0])
        b = rhs(state+.5*dt*a, dx, c[:, :, 1])
        d = rhs(state+.5*dt*b, dx, c[:, :, 1])
        e = rhs(state+dt*d, dx, c[:, :, 2])
        new = state+(dt/6)*(a+2*b+2*d+e)
        x, p, phi, work = new
        g = sample(x, dx, c[:, :, 2])[0]
        gain = np.sqrt(p*p+g)/h0[active]
        result[active, 5] = np.maximum(result[active, 5], abs(np.log(gain)-work))
        crossing = (x <= 0) & (state[0] > 0) & (result[active, 2] < 0)
        old = state[0, crossing]
        result[active[crossing], 2] = dt*(i+old/(old-x[crossing]))
        hit = np.abs(x) >= edge
        if hit.any():
            ix = active[hit]
            side = np.sign(x[hit])
            old = state[0, hit]
            fraction = (side*edge-old)/(x[hit]-old)
            result[ix, 0] = side
            result[ix, 1] = dt*(i+fraction)
            final = state[2:, hit]+fraction*(new[2:, hit]-state[2:, hit])
            result[ix, 3:5] = np.array([final[0], np.exp(final[1])]).T
            if hit.all():
                return result
            active = active[~hit]
            new = new[:, ~hit]
        state = new
    result[active, 3:5] = np.array([state[2], np.exp(state[3])]).T
    return result
