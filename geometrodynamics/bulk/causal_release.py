"""6D Einstein, massless scalar and two fluxes on a round S² times S³.

External 3D Einstein-frame metric N²(-dt²+dx²)+W² dθ². The circle
variable is log(W/sin x). The fields are the scalar, Maxwell dual
and logarithmic internal radius relative to 1/2, in that order.
"""
from dataclasses import dataclass

import numpy as np
from scipy.fft import rfft, irfft
from scipy.integrate import solve_ivp
from scipy.special import betainc


def potential(r):
    a = np.exp(-2*r)
    return a**3*(10-12*a+3*a**3), a**3*(-60+96*a-36*a**3)


@dataclass(frozen=True)
class Placement:
    peak: float
    near: bool
    flux: float = .35
    expansion: float = .06
    width: float = 1.  # exploratory scaling of the entire four-cell region

    def profile(self, z):
        cell = (np.abs(z)/self.width-.04)/.23
        gap = np.abs(cell-2)
        # B on the outer two cells or the central two cells.
        distance = np.abs(gap-(1.5 if self.near else .5))
        return self.peak*(1-.9*betainc(6, 6, np.clip(2-4*distance, 0., 1.)))

    def moments(self):
        # Integrate the degree-22 squared profile on the polynomial pieces.
        x, w = np.polynomial.legendre.leggauss(12)
        edge = np.r_[0., self.width*np.linspace(.04, .96, 17), 1.]
        h = np.diff(edge)[:, None]/2
        values = self.profile(edge[:-1, None]+h*(x+1))
        return tuple(float(np.sum(h*w*values**i)) for i in (1, 2))

    def initial(self, grid):
        mean, square = self.moments()
        base = 1-self.expansion**2+self.flux**2/2
        area = 1/(base+square/2)

        def shape(length, state):
            z, radius, slope = state
            return -radius/area, slope, -(base+.5*self.profile(z)**2)*radius

        def equator(length, state):
            return state[0]

        equator.terminal = True
        sol = solve_ivp(shape, (0, 3), (1., 0., 1.), events=equator, max_step=.005*self.width,
                        method="DOP853", rtol=3e-14, atol=2e-15, dense_output=True)
        if sol.status != 1 or abs(sol.y[2, -1]) > 1e-10:
            raise ArithmeticError("constraint solve failed")
        length = sol.t[-1]
        lapse = 2*length/np.pi
        z, W, _ = sol.sol(lapse*grid.x)
        w = np.full_like(W, lapse)
        w[1:] = W[1:]/grid.sin[1:]
        if w.min() <= 0:
            raise ArithmeticError("extra axis")
        zero = np.zeros_like(z)
        rate = zero+lapse*self.expansion
        y = np.array([np.log(w), zero+np.log(lapse), zero, zero, zero,
                      rate, rate, lapse*self.profile(z), zero+lapse*self.flux, zero])
        from scipy.optimize import brentq

        def distance(target):
            return (length-brentq(lambda l: sol.sol(l)[0]-target*self.width, 0., length))/lapse

        return y, dict(area=area, charge=area*mean, flux=area*self.flux,
                       kinetic=area*square/2, equator_radius=float(W[-1]),
                       lapse=lapse, edge=distance(.04), arrival=distance(.04 if self.near else .27))


class Meridian:
    """Even cosine collocation on a hemisphere with the regular axis limit."""
    def __init__(self, n):
        if n < 16 or n % 2:
            raise ValueError("need an even pole-to-pole resolution")
        self.x = np.linspace(0, np.pi/2, n//2+1)
        self.dx = np.pi/n
        self.sin = np.sin(self.x)
        self.cot = np.zeros_like(self.x)
        self.cot[1:-1] = 1/np.tan(self.x[1:-1])
        k = 2*np.arange(len(self.x))
        self.ik = 1j*k
        self.k2 = -k*k

    def derivatives(self, fields):
        a = rfft(np.concatenate((fields, fields[:, -2:0:-1]), axis=1))
        d = irfft(a*self.ik)[:, :len(self.x)]
        dd = irfft(a*self.k2)[:, :len(self.x)]
        d[:, [0, -1]] = 0.
        return d, dd

    def flow(self, y, check=False):
        w, s, phi, psi, r, u, v, p, b, j = y
        d, dd = self.derivatives(y[:6 if check else 5])
        wx, sx, fx, gx, rx = d[:5]
        cw, cs, cf, cg, cr = radial = d[:5]*self.cot
        radial[:, 0] = dd[:5, 0]
        n2, coupling = np.exp(2*s), np.exp(-6*r)
        V, Vp = potential(r)
        kin = p*p+coupling*b*b+12*j*j
        grad = fx*fx+coupling*gx*gx+12*rx*rx
        if not check:
            return np.array([u, v, p, b, j,
                             dd[0]+2*cw+wx*wx-u*u-1+2*n2*V,
                             dd[1]+n2*V+.5*(grad-kin),
                             dd[2]+cf+wx*fx-u*p,
                             dd[3]+cg+wx*gx-u*b+6*(j*b-rx*gx),
                             dd[4]+cr+wx*rx-u*j-(n2*Vp+3*coupling*(b*b-gx*gx))/12])

        N, W = np.exp(s), self.sin*np.exp(w)
        slope = wx+self.cot
        h = dd[0]+2*cw+wx*wx-1-cs-sx*wx-u*v+n2*V+.5*(kin+grad)
        mom = self.sin*(d[5]+(u-v)*slope-sx*u+p*fx+coupling*b*gx+12*j*rx)
        larger = np.exp(3*r)*(u+abs(slope))/N
        return dict(W=W, N=N, grad=fx, h=abs(h).max(), momentum=abs(mom).max(),
                    axis=abs(w[0]-s[0]), minimum=larger[1:].min(), theta=larger[-1],
                    dual=coupling*b, Y=u[-1]/N[-1], V=V[-1], scalar=.5*p[-1]**2/n2[-1],
                    plane=.5*coupling[-1]*b[-1]**2/n2[-1], sphere=6*j[-1]**2/n2[-1],
                    excursion=abs(r).max(), spread=np.ptp(r), electric=abs(gx/N).max())

    def step(self, y, dt):
        a = self.flow(y)
        b = self.flow(y+.5*dt*a)
        c = self.flow(y+.5*dt*b)
        d = self.flow(y+dt*c)
        return y+dt/6*(a+2*b+2*c+d)
