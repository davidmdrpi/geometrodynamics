"""Inward pulses and a linear tensor harmonic on the moving background."""
import numpy as np
from scipy.fft import dct, dst
from scipy.integrate import cumulative_simpson, simpson
from scipy.interpolate import CubicSpline

from experiments.incoming_neck.evolve import Waves
from experiments.incoming_neck.launch import Launch, profiles
from experiments.incoming_neck.probe import FIRST, GRIDS
from geometrodynamics.bulk.induced_null import Axis
from geometrodynamics.waves.vortex_energy import change
from geometrodynamics.waves.vortex_packet import K, MU

CASES = ("pair+", "pair-", "scalar", "electric", "free+", "free-",
         "magnetic+", "magnetic-", "metric+", "metric-")


class Inward(Launch):
    """Magnetic adjustment, with two initially inward characteristics."""
    def __init__(self, name, amplitude):
        self.phase = -1 if name.endswith("-") else 1
        self.name = name
        super().__init__(amplitude, coupled=not name.startswith("free"))
        # Launch.inward assumes an initial electric velocity alone.
        x = np.linspace(0., self.X, 8193)[1:]
        f = self.p["fields"](self.coord.ell(x*self.coord.speed))
        _, _, _, momentum = self.packet(x, f)
        self.inward = simpson(np.r_[0., f["W"]*f["R"]**3*momentum], dx=self.X/8192)

    def packet(self, x, f):
        pulse, slope, u, s, _, _ = profiles(x, f, self.amplitude, self.h, self.start)
        N, W, R = f["N"], f["W"], f["R"]
        scale = self.p["mass_vector"]*R**3
        phi, px = (pulse, slope) if self.name != "electric" else (0*pulse, 0*slope)
        factor = self.phase if self.name != "scalar" else 0
        pi = factor*scale*pulse
        bx = factor*scale*(slope+3*N*f["dR"]/R*pulse)
        momentum = K*(px**2+(bx/scale)**2)
        cost = 2*momentum+K*N**2*(MU*phi**2+((pi-self.h*phi)/R**3)**2)
        D = N*(f["dW"]/W+3*f["dR"]/R)
        shift = np.divide(momentum, D, out=np.zeros_like(momentum), where=momentum != 0)
        return (phi, px, u, s, shift, cost), pi, bx, momentum

    def sample(self, x, f):
        return self.packet(x, f)[0]

    def data(self, x, sign):
        if sign != self.phase:
            raise ValueError("phase is fixed when solving the constraints")
        q, v = super().data(x, sign)
        f = self.p["fields"](self.coord.ell(x*self.coord.speed))
        _, q[7], v[7], _ = self.packet(x, f)
        return q, v


def prepare(name):
    if name not in CASES:
        raise ValueError(name)
    original = Launch()
    if name.startswith("metric"):
        return Launch(metric=True), original.energy
    if name.startswith("magnetic"):
        return original, original.energy
    trial = Inward(name, .004)
    return Inward(name, .004*np.sqrt(original.energy/trial.energy)), original.energy


class Screen(Waves):
    """No feedback at first order from the reflection-even S³ tensor."""
    def __init__(self, launch, n, tensor):
        super().__init__(launch, n)
        self.axis = launch.axis if hasattr(launch, "axis") else Axis.vortex(launch.p)
        self.tensor = tensor

    def initial(self, sign):
        z = super().initial(sign)
        if self.tensor:
            seed = np.zeros((2, 1, self.n))
            seed[0, 0, 0] = 1.
            z = np.concatenate((z, seed), axis=1)
        return z

    def wave(self, q):
        return .5*(dct(q, type=3, n=self.m)+q[0])

    def slope(self, q):
        return -.5*dst((self.k[0]*q)[1:], type=3, n=self.m)

    def rhs(self, state):
        dz = super().rhs(state[:, :8])
        if not self.tensor:
            return dz
        g = self.grid
        q, v = state
        h, ht = q[8], v[8]
        s, r = self.wave(q[0]-3*q[2]), self.wave(q[2])
        chi = g.chi+self.wave(q[3])
        mass = (g.N/g.R)**2*np.exp(2*(s-r))*(8+2*g.F*np.sin(chi)**2)
        force = ((g.w+3*g.r+self.slope(q[1]))*self.slope(h)
                 - self.wave(v[1])*self.wave(ht)-mass*self.wave(h))
        projected = dct(force, type=2)[:self.n]/self.m
        projected[0] *= .5
        return np.concatenate((dz, np.stack([ht, projected-self.k2[0]*h])[:, None]), axis=1)

    def observe(self, state, t):
        row = super().observe(state[:, :8], t)
        q, v = change(state[:, :8], -1)
        force = self.rhs(state)[1]
        acc = change(force[:8], -1).sum(1)
        xx = -(self.k2*q).sum(1)
        y, rate = q.sum(1), v.sum(1)
        c, h, e, direct = self.axis.read(y, rate, acc, xx)
        shape = maximum = 0.
        if self.tensor:
            a, at = state[:, 8]
            shape = self.axis.tensor(y[0], rate[0], rate[2], at.sum(), force[8].sum(), -self.k2[0]@a)
            grid = np.r_[self.wave(a), a.sum(), a@((-1.)**np.arange(self.n))]
            maximum = .001*np.max(abs(grid))
        return (*row[8:], np.exp(y[0]), c, h, e, shape, maximum, abs(h-direct))


def run(name, n, steps):
    launch, target = prepare(name)
    solver = Screen(launch, n, name.startswith("pair"))
    t = np.r_[FIRST, .805]
    raw = solver.evolve(-1 if name.endswith("-") else 1, t, steps)
    clock = cumulative_simpson(raw[:, 3], x=t, initial=0.)
    interp = CubicSpline(clock, raw[:, 4:8], extrapolate=False)(FIRST)
    if not np.isfinite(interp).all():
        raise ValueError("incomplete proper-time coverage")
    return dict(name=name, n=n, steps=steps, energy=launch.energy, target=target, inward=launch.inward,
                amplitude=launch.amplitude, flux_error=abs(launch.residual), lapse=launch.p["lapse"],
                errors=np.max(raw[:, [0, 1, 2, 9]], axis=0).tolist(), maximum=max(raw[:, 8]),
                **{key: x.tolist() for key, x in zip(("C", "H", "E", "tensor"), interp.T)})
