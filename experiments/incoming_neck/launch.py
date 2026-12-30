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


def metric_shell(x, f, phi, px, h):
    """Review #457 control. Integrate the linear constraint for y = 1-exp(-2S)."""
    N, W, R = f['N'], f['W'], f['R']
    D = N*(f['dW']/W+3*f['dR']/R)
    kinetic = 1.5*K*px**2
    potential = .5*K*N**2*(MU+h*h/R**6)*phi**2
    P = N**2*(f['Lambda']+f['H']**2/4+1.5*f['wound']*(np.sin(f['chi'])/R)**2
              + .5*(f['g']/W)**2+f['U']-3/R**2)
    # Restrict quadrature to a regular interval containing the shell and taper.
    on = (x > .10) & (x < 1.)
    if not np.all(D[on] > 0):
        raise ValueError("singular radial constraint")

    def integral(v):
        return cumulative_simpson(2*v/D[on], x=x[on], initial=0.)

    factor = np.exp(integral((P-kinetic)[on]))
    y = factor*integral((kinetic+potential)[on]/factor)
    if not np.all(y < 1):
        raise ValueError("singular metric launch")
    raw = np.zeros_like(x)
    raw[on] = -.5*np.log1p(-y)
    raw[x <= .15] = 0.
    # Smoothly transfer the remaining constraint to the magnetic field.
    t = np.clip((x-.76)/.19, 0., 1.)
    keep = betainc(10, 10, 1-t)
    drop = (t*(1-t))**9/(.19*beta(10, 10))
    s = raw*keep
    source = kinetic+np.exp(2*raw)*potential+np.expm1(2*raw)*P
    Dsx = keep*source-D*drop*raw
    cost = 2*(kinetic+np.exp(2*s)*potential)
    transfer = cost+2*(np.expm1(2*s)*P-Dsx)
    transfer[(x <= .76) | (x >= .95)] = 0.
    return CubicSpline(x, s), transfer, cost


class Launch:
    def __init__(self, amplitude=.004, coupled=True, start=.95, cells=8192, *, metric=False, compensator=1, where=None):
        self.p, self.coord = where or space()
        self.amplitude, self.start = amplitude, start
        self.h = pull(self.p) if coupled else 0.
        self.X = np.pi/(2*self.coord.speed)
        if not (.95 <= start < self.X-.4 and cells >= 512 and amplitude >= 0):
            raise ValueError("launch parameters")
        x = np.linspace(0., self.X, cells+1)
        # The first point is identically unperturbed. Avoid evaluating W'/W there.
        f = self.p['fields'](self.coord.ell(x[1:]*self.coord.speed))
        if compensator not in (-1, 1):
            raise ValueError("compensator sign")
        phi, px, u, s, _, cost = self.sample(x[1:], f)
        self.metric = None
        transfer = cost
        if metric:
            self.metric, transfer, cost = metric_shell(x[1:], f, phi, px, self.h)
        B = f['N']*f['B']
        credit = 2*u*(4*s+6*u)

        def derivative(k):
            delta = k*k*credit-transfer
            if not np.all(B*B+delta > 0):
                raise ValueError("magnetic energy exhausted")
            return np.r_[0., f['W']*delta/(np.sqrt(B*B+delta)+B)]

        def change(k):
            return simpson(derivative(k), x=x)

        self.k = compensator*brentq(change, 0., .05, xtol=1.e-18)
        A = cumulative_simpson(derivative(self.k), x=x, initial=0.)
        self.residual = A[-1]
        A[-1] = 0.
        self.potential = CubicSpline(x, A)
        self.withdrawal = -change(0.)
        self.period = simpson(np.r_[0., f['W']*B], x=x)
        self.min_fraction = np.min(1-transfer/B**2)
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
        edge = .15
        if self.metric is not None:
            q[0] = np.where((x > .15) & (x < .95), self.metric(x), 0.)
            edge = .76
        q[4] = np.where(x <= edge, 0., self.potential(x)/f['W']**2)
        v[0], v[1], v[2] = shift+self.k*s, self.k*u, self.k*u
        q[6], v[6] = phi, px
        v[7] = sign*self.p['mass_vector']*f['R']**3*px
        return q, v
