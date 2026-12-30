"""First exchange of four #458 launches, with the original implicit evolution."""
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.integrate import cumulative_simpson, simpson
from scipy.interpolate import CubicSpline

from experiments.closure_ledger import loaded_space_vibrations_probe as cases
from geometrodynamics.bulk.induced_null import Axis
from geometrodynamics.waves.loaded_space import Loaded, Stepper

NAMES = ("K4", "K5", "R3", "L1")
GRIDS = ((40, .10), (48, .075))
CLOCK = np.arange(201)/200


def sample(clock, rows):
    values = CubicSpline(clock, rows, extrapolate=False)(CLOCK)
    if not np.isfinite(values).all():
        raise ValueError("incomplete proper-time coverage")
    radius, curve, H = values.T
    return dict(early=float(-simpson(curve[:51], x=CLOCK[:51])),
                control=float(4*simpson(radius[:51], x=CLOCK[:51])),
                later=float(4*simpson(radius[150:], x=CLOCK[150:])),
                minimum=float(H.min()), C=curve.tolist(), log_radius=radius.tolist())


def run(name, n, dt):
    p = cases.space(name)
    b = p["b"]
    model = Loaded(p, n).rest(cases.REST[name][2]*b**3)
    axis = Axis.vortex(p, model.fluxes[1])
    # u = 2(asinh(ell/b)/top)^2 - 1. At the pole u_x=0.
    top = np.arcsinh(p["end"]/b)
    xx = cheb.chebval(-1., cheb.chebder(model.rows[0][-1], axis=0))
    xx *= 4*(axis.lapse/(b*top))**2
    starts = [model.solve(model.matched(a), a) for a in (0., np.pi/2)]
    y, v = (np.stack(x, -1) for x in zip(*(s[:2] for s in starts)))
    T = model.packet.time
    count = int(np.ceil(T/dt))
    step = Stepper(model, T/count)
    rows, errors = [], []
    for i in range(int(1.1*count)+1):
        acc = step.wide.rhs(y, v)
        C, M = step.wide.rhs(y, v, True)
        q, rate, force = (np.einsum("ij,ijk->ik", model.tip, z) for z in (y, v, acc))
        c, h, _, matter = axis.read(q, rate, force, np.einsum("j,ijk->ik", xx, y[:3]))
        rows.append([np.exp(q[0]), q[2], c, h])
        errors.append([np.max(np.median(abs(C), axis=0))*b**2, max(abs(q[0]-q[1])),
                       max(abs(h-matter)), np.max(abs(M))*b**2])
        if i < int(1.1*count):
            y, v, ok = step.step(y, v)
            if not ok.all():
                raise ValueError("Radau iteration failed")
    result = []
    for pair in np.array(rows).transpose(2, 0, 1):
        clock = cumulative_simpson(pair[:, 0], dx=1/count, initial=0.)
        result.append(sample(clock, pair[:, 1:]))
    return dict(name=name, n=n, dt=T/count, T=T, fluxes=list(model.fluxes),
                errors=np.max(errors, axis=0).tolist(), phases=result)
