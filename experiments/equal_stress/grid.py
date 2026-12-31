"""Local midpoint evolution. Only diagnostics use cosine transformations."""
from math import comb

import numpy as np
from scipy.fft import dct, dst
from scipy.ndimage import correlate1d

from experiments.incoming_neck.evolve import Waves
from geometrodynamics.waves.vortex_energy import Samples, change, source


def nodes(n):
    return (np.arange(n)+.5)*np.pi/(2*n)


def weights(dx, radius=8):
    j = np.arange(1, radius+1)
    a = np.array([(-1)**(i+1)*comb(2*radius, radius-i)/comb(2*radius, radius)
                  for i in range(1, radius+1)])
    d = a/(j*dx)
    dd = 2*a/(j*dx)**2
    return np.r_[-d[::-1], 0., d], np.r_[dd[::-1], -2*dd.sum(), dd]


def stencil(y, kernel, parity):
    w = len(kernel)//2
    pad = np.concatenate((y[:, :w][:, ::-1], y, parity*y[:, -w:][:, ::-1]), axis=1)
    return correlate1d(pad, kernel, axis=1)[:, w:-w]


class Derivative:
    def __init__(self, speed, n, odd):
        self.k = speed*(2*np.arange(n)+int(odd))
        self.odd = odd

    def both(self, y):
        if self.odd:
            z = -self.k*dct(y, type=4)/(2*len(y))
            return dst(z, type=4), dct(self.k*z, type=4)
        z = -self.k*dct(y)/(2*len(y))
        return dst(z[1:], type=3, n=len(y)), dct(self.k*z, type=3)

    def __matmul__(self, y):
        return self.both(y)[0]


class Check(Samples):
    def derivatives(self, y):
        return np.array([self.D[i].both(row) for i, row in enumerate(y)]).transpose(1, 0, 2)


class Grid(Waves):
    def __init__(self, launch, n):
        self.launch, self.n = launch, n
        coord, p = launch.coord, launch.p
        self.x = nodes(n)/coord.speed
        self.grid = g = Samples(p, coord, nodes(n))
        self.odd = np.array(g.odd)
        self.parity = np.where(self.odd[:, None], -1., 1.)
        self.d, self.dd = weights(self.x[1]-self.x[0])
        u, r = g.w, g.r
        b = u+3*r
        self.drift = np.array([0*u, 2*b, b, b, 3*(u+r), 3*(u+r), b, u-3*r])
        self.m = m = 5*n//4
        self.check = c = Check(p, coord, nodes(m))
        c.D = [Derivative(coord.speed, m, odd) for odd in self.odd]
        c.aH = g.aH = launch.h
        self.equator = (-1.)**np.arange(n)

    def initial(self, sign):
        return change(np.stack(self.launch.data(self.x, sign)))

    def rhs(self, state):
        q, v = state
        dx = stencil(q, self.d, self.parity)
        acc = stencil(q, self.dd, self.parity)+self.drift*dx+source(self.grid, q, dx, v)
        return np.stack([v, acc])

    def modes(self, state):
        q = change(state, -1)
        a = dct(q)/self.n
        a[:, ~self.odd, 0] *= .5
        a[:, self.odd] = dct(q[:, self.odd], type=4)/self.n
        return a

    def diagnostics(self, modes):
        q, v = (self.physical(y) for y in modes)
        C, M = self.check.rhs(q, v, True)
        b2 = self.launch.p["b"]**2
        a = modes[0]
        return [a[2].sum(), a[1]@self.equator, b2*np.max(abs(C)), b2*np.max(abs(M)),
                abs((a[0]-a[1]).sum())]


class Compensated(Grid):
    """Apply the same stencils to first differences, preserving small increments."""
    def __init__(self, launch, n, radius=12, rate=0):
        super().__init__(launch, n)
        self.width = radius
        d, dd = weights(self.x[1]-self.x[0], radius)
        # Partial summation factors the difference from the stencil.
        half = -np.cumsum(d[:radius])
        self.first = np.r_[half, half[::-1]]
        half = -np.cumsum(dd[:radius])
        self.second = np.r_[half, -half[::-1]]
        self.filter = (np.array([(-1)**i*comb(16, i)*rate/65536 for i in range(17)])
                       if rate else None)

    def differences(self, y):
        w = self.width
        pad = np.concatenate((y[:, :w][:, ::-1], y, self.parity*y[:, -w:][:, ::-1]), axis=1)
        return np.diff(pad)

    def stage(self, base, inc):
        q, v = base+inc
        w = self.width
        diff = self.differences(base[0])+self.differences(inc[0])
        dx = correlate1d(diff, self.first, axis=1)[:, w:1-w]
        dxx = correlate1d(diff, self.second, axis=1)[:, w:1-w]
        r = dxx+self.drift*dx+source(self.grid, q, dx, v)
        if self.filter is not None:
            r -= stencil(v, self.filter, self.parity)
        return np.stack([v, r])

    def rhs(self, state):
        return self.stage(state, np.zeros_like(state))

    def increment(self, z, low, dt):
        a = self.stage(z, low)
        b = self.stage(z, low+(.5*dt)*a)
        c = self.stage(z, low+(.5*dt)*b)
        d = self.stage(z, low+dt*c)
        return low+(dt/6)*(a+2*b+2*c+d)

    def integrate(self, sign, outputs, steps):
        z = self.initial(sign)
        low = np.zeros_like(z)
        dt = .001/steps
        self.observe(z, 0.)
        for i in range(1, outputs):
            for _ in range(steps):
                inc = self.increment(z, low, dt)
                new = z+inc
                low = inc-(new-z)
                z = new
            self.observe(z, i/1000)


class Eighth(Compensated):
    """Fixed-step eighth-order formula, with the same compensated increments."""
    def integrate(self, sign, outputs, steps):
        from scipy.integrate import DOP853
        z = self.initial(sign)
        low = np.zeros_like(z)
        k = np.empty((len(DOP853.B), z.size))
        dt = .001/steps
        A = [dt*a[:j] for j, a in enumerate(DOP853.A)]
        B = dt*DOP853.B
        self.observe(z, 0.)
        for i in range(1, outputs):
            for _ in range(steps):
                for j, a in enumerate(A):
                    stage = low+(a@k[:j]).reshape(z.shape)
                    k[j] = self.stage(z, stage).ravel()
                inc = low+(B@k).reshape(z.shape)
                new = z+inc
                low = inc-(new-z)
                z = new
            self.observe(z, i/1000)
