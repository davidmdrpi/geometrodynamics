"""Round, reflection-even vortex equilibria at fixed dimensional q, Λ, v and M."""
import math

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

from experiments.closure_ledger import second_flux_vortex_probe as static


def reference(tip=3e-5, tol=3e-8):
    """Same background construction as vortex_push_probe.background(.52)."""
    seed = static.Space(.1, .7, .8, 3., tip=tip)
    return static.Space(.1, .7, .52, 3., seed, tip=tip, tol=tol)


def floor(q2, period):
    """Necessary condition at a static minimum. Period is ∫ BW dl over half."""
    if min(q2, period) <= 0:
        raise ValueError("positive charges required")
    return brentq(lambda b: 2*b**4+b**6/(4*period**2)-2*q2, 0., q2**.25)


def measure(s):
    ell, weights = s._points()
    f = s.fields(ell)
    W, R, N = f['W'], f['R'], f['N']/s.lapse
    # Complete the small excluded disk to leading order.
    disk = .5*(s.b*s.tip)**2
    P = math.sqrt(s.p2)
    phi = weights@(W*f['B']) + disk*P/s.b**3
    chi = np.sin(f['chi'])
    norm = weights@(N*W*R**3*(f['dchi']**2+3*(chi/R)**2))+disk*3*s.b*chi[0]**2
    residual, support = s.errors()
    if (not np.isfinite([phi, norm, residual, support]).all()
            or min(W.min(), N.min(), R.min(), f['g'].min(), s.wound, s.end) <= 0):
        raise ValueError('irregular branch')
    return dict(b=s.b, period=phi, F=s.wound, P=P, slope=-2*P/norm,
                equator=s.fields(np.array([s.end]))['R'][0], end=s.end,
                constraint=residual, support=abs(support), minimum_R=R.min())


class Branch(static.Space):
    """Let P and F adjust at prescribed b. Use the existing static ODEs and diagnostics."""
    def __init__(self, ref, b, near, tol=2e-7):
        self.b, self.tip = b, ref.tip
        self.q2, self.mass, self.Lambda, self.v = ref.q2, ref.mass, ref.Lambda, ref.v
        self.scale = ref.scale
        top, l = math.asinh(1.6/b), self.tip*b
        grid = np.linspace(0, 1, 240)
        self.where = lambda ell: np.arcsinh((ell-l)*math.sinh(top)/(self.end-l))/top
        initial = near.found.sol(grid)*near.scale/self.scale
        # Scale the magnetic integration constant to order unity.
        guess = [math.sqrt(near.p2)/ref.b**2, near.wound, near.end]

        def equations(x, z, p):
            P, F, end = p
            speed = (end-l)*top*np.cosh(top*x)/math.sinh(top)
            return speed*static.slopes(z*self.scale, self.q2, P*P*ref.b**4,
                                       self.Lambda/2, F, self.v, self.mass)/self.scale

        def ends(first, last, p):
            n, dn, W, dW, R, dR, chi, dc, g, dg = first*self.scale[:, 0]
            P, F, _ = p
            three, two = 2*self.q2/b**6, P*P*ref.b**4/(4*b**6)
            rest = (self.Lambda+static.potential(0., self.v, self.mass)[0])/2
            n2 = (three+two-rest)/4
            r2 = ((2-F*np.sin(chi)**2)/b**2-rest-three+two)/4
            w3 = -((rest-three+3*two+dg*dg)/2+n2+3*r2)/3
            g3 = -dg*(2*w3+self.mass**2/4+n2+3*r2)/4
            return np.array([n-n2*l*l, (dn-2*n2*l)*b, W/l-1-w3*l*l, dW-1-3*w3*l*l,
                R/b-1-r2*l*l, dR-2*b*r2*l, dc-1.5*np.sin(chi)*np.cos(chi)*l/b**2,
                (dg-g/l-2*g3*l*l)/b, *last[[1, 3, 5, 9]], last[6]*self.scale[6, 0]-np.pi/2])

        with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
            self.found = solve_bvp(equations, ends, grid, initial, p=guess, tol=tol,
                                   max_nodes=10000)
        if not self.found.success:
            raise ValueError(self.found.message)
        P, self.wound, self.end = self.found.p
        if P <= 0:
            raise ValueError("nonpositive P")
        self.p2 = (P*ref.b**2)**2
        self.lapse = math.exp(-self.found.y[0, -1])
