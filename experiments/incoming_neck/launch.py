"""A quiet inner collar, an inward packet and fixed total magnetic flux."""
from functools import lru_cache

import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import betainc, beta

from experiments.closure_ledger.vortex_packet_probe import setup
from geometrodynamics.waves.vortex_energy import Coordinate
from geometrodynamics.waves.vortex_packet import K, MU, pull


@lru_cache(None)
def space():
    p, _ = setup()
    p["analytic_axis"] = True
    return p, Coordinate(p)


def profiles(x, f, amplitude, h, start):
    z = (x-.45)/.30
    bump = np.maximum(0., 1-z*z)
    phi = .30*amplitude*bump**10
    px = -20*amplitude*z*bump**9
    N, W, R = f['N'], f['W'], f['R']
    D = N*(f['dW']/W+3*f['dR']/R)
    # Smooth exterior transition, constant toward the equator.
    y = np.clip((x-start)/.4, 0., 1.)
    step = betainc(10, 10, y)
    slope = (y*(1-y))**9/(.4*beta(10, 10))
    if not np.all(D[(slope > 0) | (bump > 0)] > 0):
        raise ValueError("singular expansion rate")

    def divide(v):
        return np.divide(v, D, out=np.zeros_like(v), where=v != 0)

    u = N*step
    s = u+4*N*divide(slope)
    momentum = K*px**2
    cost = K*(3*px**2+N**2*(MU+h*h/R**6)*phi**2)
    return phi, px, u, s, divide(momentum), cost


class Launch:
    def __init__(self, amplitude=.004, coupled=True, start=.95, cells=8192):
        self.p, self.coord = space()
        self.amplitude, self.start = amplitude, start
        self.h = pull(self.p) if coupled else 0.
        self.X = np.pi/(2*self.coord.speed)
        if not (.95 <= start < self.X-.4 and cells >= 512 and amplitude >= 0):
            raise ValueError("launch parameters")
        x = np.linspace(0., self.X, cells+1)
        # The first point is identically unperturbed. Avoid evaluating W'/W there.
        f = self.p['fields'](self.coord.ell(x[1:]*self.coord.speed))
        _, px, u, s, _, cost = self.sample(x[1:], f)
        B = f['N']*f['B']
        credit = 2*u*(4*s+6*u)

        def derivative(k):
            delta = k*k*credit-cost
            if not np.all(B*B+delta > 0):
                raise ValueError("magnetic energy exhausted")
            return np.r_[0., f['W']*delta/(np.sqrt(B*B+delta)+B)]

        def change(k):
            return simpson(derivative(k), x=x)

        self.k = brentq(change, 0., .05, xtol=1.e-18)
        A = cumulative_simpson(derivative(self.k), x=x, initial=0.)
        self.residual = A[-1]
        A[-1] = 0.
        self.potential = CubicSpline(x, A)
        self.withdrawal = -change(0.)
        self.period = simpson(np.r_[0., f['W']*B], x=x)
        self.min_fraction = np.min(1-cost/B**2)
        weight = f['W']*f['R']**3
        self.energy = simpson(np.r_[0., weight*cost/2], x=x)
        self.inward = simpson(np.r_[0., weight*K*px**2], x=x)

    def sample(self, x, f):
        return profiles(x, f, self.amplitude, self.h, self.start)

    def data(self, x, sign):
        if sign not in (1, -1) or not np.all((x > 0) & (x <= self.X)):
            raise ValueError("expected phase ±1 and interior samples")
        f = self.p['fields'](self.coord.ell(x*self.coord.speed))
        phi, px, u, s, shift, _ = self.sample(x, f)
        q = np.zeros((8, len(x)))
        v = np.zeros_like(q)
        q[4] = np.where(x <= .15, 0., self.potential(x)/f['W']**2)
        v[0], v[1], v[2] = shift+self.k*s, self.k*u, self.k*u
        q[6], v[6] = phi, px
        v[7] = sign*self.p['mass_vector']*f['R']**3*px
        return q, v
