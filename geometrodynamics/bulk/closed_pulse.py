"""Closed, reflection-even scalar waves in the fixed magnetic product sector.

q3 = exp(2s)(-dt²+dx²) + W² dtheta². Evolve w=log(W/sin x) through
the regular pole, on [0, pi/2]. Rates are conformal time derivatives.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

EPS = .05
B = 1 - 2*EPS
C = 1 - 4*EPS
VOLUME = (B*C)**1.5
TENSION = (B+C)/(2*VOLUME)
DENSITY = (B-C)/(2*EPS*VOLUME)
FLUX = np.sqrt(2*DENSITY)*(C/2)**1.5


@dataclass(frozen=True)
class Launch:
    mean: float
    amplitude: float  # signed, positive at the equator
    expansion: float = .06

    @property
    def area(self):
        """Sphere area divided by 4 pi."""
        return 1/(1-self.expansion**2 + self.mean**2/2 + self.amplitude**2/4)

    def velocity(self, z):
        return self.mean+self.amplitude*np.cos(np.pi*z)

    def acceleration(self, z):
        # z_l = -W/area, z_ll = -integral_0^z (1-H²+u²/2) dz
        d = self.amplitude
        return -(z/self.area + self.mean*d*np.sin(np.pi*z)/np.pi
                 + d*d*np.sin(2*np.pi*z)/(8*np.pi))

    def initial(self, grid):
        """Integrate proper distance from a smooth axis to the first equator."""
        def equator(length, y):
            return y[0]

        equator.terminal = True
        sol = solve_ivp(lambda l, y: (y[1], self.acceleration(y[0])), (0, 10),
                        (1., 0.), method="DOP853", events=equator, dense_output=True,
                        atol=2e-15, rtol=3e-14)
        if not sol.t_events[0].size:
            raise ValueError("no regular equator")
        lapse = 2*sol.t_events[0][0]/np.pi
        z, slope = sol.sol(lapse*grid.x)
        radius = -self.area*slope
        f = np.full_like(z, lapse)
        f[1:] = radius[1:]/grid.sin[1:]
        if np.min(f) <= 0:
            raise ValueError("interior axis")
        zero = np.zeros_like(z)
        rate = zero+self.expansion*lapse
        return np.array([np.log(f), zero+np.log(lapse), zero,
                         rate, rate, lapse*self.velocity(z)])


class Grid:
    def __init__(self, n):
        if n < 8 or n % 2:
            raise ValueError("need even pole-to-pole grid")
        self.x = np.linspace(0, np.pi/2, n//2+1)
        self.dx = np.pi/n
        self.sin = np.sin(self.x)
        self.cot = np.zeros_like(self.x)
        self.cot[1:-1] = 1/np.tan(self.x[1:-1])

    def derivatives(self, y):
        """Fourth order, reflecting both ends. cot(x) f_x -> f_xx at zero."""
        a = np.concatenate((y[:, 2:0:-1], y, y[:, -2:-4:-1]), axis=1)
        left, right, far_l, far_r = a[:, 1:-3], a[:, 3:-1], a[:, :-4], a[:, 4:]
        first = (8*(right-left)-(far_r-far_l))/(12*self.dx)
        second = (16*(left+right-2*y)-(far_l+far_r-2*y))/(12*self.dx**2)
        radial = first*self.cot
        radial[:, 0] = second[:, 0]
        return first, second, radial

    def rhs(self, y):
        w, s, phi, u, v, p = y
        (wx, sx, px), (wxx, sxx, pxx), (cw, cs, cp) = self.derivatives(y[:3])
        n2 = np.exp(2*s)
        return np.array((u, v, p, wxx+2*cw+wx*wx-u*u-1+2*n2,
                         sxx+n2+.5*(px*px-p*p), pxx+cp+wx*px-u*p))

    def step(self, y, dt):
        a = self.rhs(y)
        b = self.rhs(y+.5*dt*a)
        c = self.rhs(y+.5*dt*b)
        d = self.rhs(y+dt*c)
        return y+dt/6*(a+2*b+2*c+d)

    def diagnostics(self, y):
        w, s, phi, u, v, p = y
        (wx, sx, px, ux), second, (cw, cs, cp, cu) = self.derivatives(y[:4])
        lapse = np.exp(s)
        radius = np.exp(w)*self.sin
        log_slope = wx+self.cot
        h = second[0]+2*cw+wx**2-1-cs-sx*wx-u*v+lapse**2+.5*(p**2+px**2)
        # Multiply mixed constraint by sin x to avoid dividing axis defects by x.
        momentum = self.sin*(ux+(u-v)*log_slope-sx*u+p*px)
        margin = 1-EPS/B*(px**2-p**2)/lapse**2
        larger = (u+abs(log_slope))/lapse
        speed = u[-1]/lapse[-1]
        # Derivative of W_t/N² from the equatorial constraint and W wave equation.
        source = radius[-1]*(1-(.5*p[-1]**2+v[-1]*u[-1])/lapse[-1]**2)
        current = -radius*p*px
        return dict(minimum=float(larger[1:].min()), equator=float(speed),
                    budget=float(radius[-1]*speed/lapse[-1]), source=float(source),
                    h=float(abs(h).max()), momentum=float(abs(momentum).max()),
                    axis=float(abs(w[0]-s[0])), margin=float(margin.min()),
                    charge=float(self.dx*(np.sum(radius*p)-.5*radius[-1]*p[-1])),
                    flow=float(current[len(current)//2]),
                    slice_margin=float((1-EPS/B*(px/lapse)**2).min()),
                    convexity=float((np.minimum(u, v)/lapse).min()))
