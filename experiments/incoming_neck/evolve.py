"""Cosine projection in conformal distance with an independent monitor."""
from types import SimpleNamespace

import numpy as np
from scipy.fft import dct, dst

from geometrodynamics.waves.vortex_energy import Galerkin, Samples, change, source


class Waves:
    def __init__(self, launch, n, damping=0., sine=False):
        self.launch, self.n = launch, n
        coord, p = launch.coord, launch.p
        self.m = m = 2*n
        theta = (np.arange(m)+.5)*np.pi/(2*m)
        self.x = theta/coord.speed
        self.grid = g = Samples(p, coord, theta)
        self.check, basis = Samples.monitor(SimpleNamespace(p=p, n=n+13, coord=coord))
        self.check.aH = g.aH = launch.h
        self.basis = basis[:, :, :n].copy()
        self.odd = odd = np.array(g.odd)
        self.k = (2*np.arange(n)+odd[:, None])*coord.speed
        self.k2 = self.k*self.k
        u, l = g.w, g.r
        self.drift = np.array([0*u, 2*(u+3*l), u+3*l, u+3*l, 3*(u+l), 3*(u+l), u+3*l, u-3*l])

        self.drag = damping*(self.k/(2*n*coord.speed))**24
        self.weak = None
        if sine:
            self.weak = Galerkin(p, n, damping=damping, sine=True)
            self.weak.grid.aH = launch.h

    def project(self, values):
        """Cosine coefficients with the unhalved physical constant term."""
        a = self.odd
        out = np.empty((8, self.n))
        out[a] = dct(values[a], type=4)[:, :self.n]
        out[~a] = dct(values[~a], type=2)[:, :self.n]
        out[~a, 0] *= .5
        return out/self.m

    def physical(self, q):
        a = self.odd
        out = np.empty((8, self.m))
        out[a] = .5*dct(q[a], type=4, n=self.m)
        out[~a] = .5*(dct(q[~a], type=3, n=self.m)+q[~a, :1])
        return out

    def gradient(self, q):
        a, z = self.odd, -self.k*q
        out = np.empty((8, self.m))
        out[a] = .5*dst(z[a], type=4, n=self.m)
        out[~a] = .5*dst(z[~a, 1:], type=3, n=self.m)
        return out

    def rhs(self, state):
        q, v = state
        if self.weak is not None:
            return np.stack([v, self.weak.rhs(q, v)])
        dx = self.gradient(q)
        f = source(self.grid, self.physical(q), dx, self.physical(v))
        return np.stack([v, self.project(self.drift*dx+f)-self.k2*q-self.drag*v])

    def initial(self, sign):
        return np.stack([self.project(change(a)) for a in self.launch.data(self.x, sign)])

    def observe(self, state, t):
        g = self.check
        q, v = [change(a, -1) for a in state]
        point = [(self.basis@a[..., None])[..., 0] for a in (q, v)]
        C, M = g.rhs(*point, True)
        r, rate = q[2].sum(), v[2].sum()
        phi, pi = q[6:].sum(axis=1)
        pt, bt = v[6:].sum(axis=1)
        axis = abs((q[0]-q[1]).sum())
        b2 = self.launch.p['b']**2
        return (t, r, rate, phi, pi, pt, bt, pi-g.aH*phi,
                b2*np.max(abs(C)), b2*np.max(abs(M)), axis)

    def evolve(self, sign, times, steps):
        """Fixed RK4 substeps on each 0.005 output interval or shorter remainder."""
        z = self.initial(sign)
        out = []
        now = 0.
        for t in times:
            if not np.isfinite(t) or t < now or steps < 1:
                raise ValueError("invalid output grid")
            count = max(1, int(np.ceil((t-now)/.005-1e-10)))*steps if t > now else 0
            if count:
                dt = (t-now)/count
                for _ in range(count):
                    a = self.rhs(z)
                    b = self.rhs(z+.5*dt*a)
                    c = self.rhs(z+.5*dt*b)
                    d = self.rhs(z+dt*c)
                    z += (dt/6)*(a+2*b+2*c+d)
            out.append(self.observe(z, t))
            now = t
        return np.array(out)
