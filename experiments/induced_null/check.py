"""Independent checks. The #456 zero crossings were known before registration."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from experiments.closure_ledger.vortex_push_probe import background
from experiments.flux_activation.witness import PARAMS, background as explicit, closed_slice
from experiments.incoming_neck.launch import Launch
from geometrodynamics.bulk.induced_null import Axis
from geometrodynamics.waves.vortex_energy import Coordinate
from geometrodynamics.waves.vortex_packet import pull
from . import incoming, loaded


class Inflection:
    def __init__(self):
        self.p = explicit()
        self.coord = Coordinate(self.p)
        self.h = pull(self.p)
        a = 1/16
        self.axis = Axis(.2, 1., .01/a**2, -1/a**2, PARAMS["period"]/a**2,
                         np.sqrt(PARAMS["vev2"])/a, self.p["mass_vector"], PARAMS["wound"])

    def data(self, x, sign):
        f = closed_slice(np.sin(16*x)**2, sign=sign, **PARAMS)
        y = np.zeros((8, len(x)))
        v = np.zeros_like(y)
        y[7], v[6] = f["Pi"], f["scalar_rate"]
        return y, v


def witness(n):
    launch = Inflection()
    solver = incoming.Screen(launch, n, False)
    t = np.linspace(0, .02, 401)
    result = []
    for sign in (1, -1):
        raw = solver.evolve(sign, t, 1)
        tau = cumulative_simpson(raw[:, 3], x=t, initial=0.)
        values = CubicSpline(tau, raw[:, 4:7]/launch.p["b"]**2)
        zero = brentq(lambda u: values(u)[0], 0., tau[-1])
        result.append(dict(sign=sign, crossing=zero, at_01=values(.01).tolist(),
                           residual=float(max(raw[:, 9]))))
    return result


def static():
    p = Launch().p
    refined = background(.52, tip=1.5e-5, tol=3e-9)
    refined.update(q2=p["q2"], mass_vector=p["mass_vector"])

    def jets(a):
        return a.b**2*np.array([a.sphere, a.circle])

    def gap(q):
        return (jets(Axis.vortex(q))-jets(Axis.vortex(q, cutoff=6e-5))).tolist()

    return dict(errors=p["errors"], D_refined=(jets(Axis.vortex(p))-jets(
        Axis.vortex(refined, cutoff=1.5e-5))).tolist(),
        cutoff={"D": gap(p), **{k: gap(loaded.cases.space(k)) for k in loaded.NAMES}})
