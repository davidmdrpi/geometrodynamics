"""Exploratory nonsymmetric surface test after scanning time functions."""
import numpy as np
from scipy.integrate import cumulative_simpson, simpson

from geometrodynamics.bulk.closed_pulse import Grid, Launch


def check(n, end=1.65):
    grid = Grid(n)
    y = Launch(.8, -.95).initial(grid)
    x = grid.x
    steps = int(np.ceil(4*end/grid.dx))
    dt = end/steps
    # T=t(1+cos²(x)/4), future normal proportional to (1,v).
    f = 1+.25*np.cos(x)**2
    vt = .5*np.sin(x)*np.cos(x)/f
    trace = []
    for j in range(steps+1):
        t = j*dt
        w, s, phi, u, r, p = y
        wx, sx, px = grid.derivatives(y[:3])[0]
        v = t*vt
        vx = t*(.5*np.cos(2*x)/f+vt**2)
        scale = np.exp(-s)/np.sqrt(1-v*v)
        radial = scale*(r+v*sx+(vx+v*vt)/(1-v*v))
        angular = scale*(u+v*wx+.5*t*np.cos(x)**2/f)
        W = grid.sin*np.exp(w)
        i = n//4
        cap = simpson((W*p)[:i+1], x=x[:i+1])
        trace.append([t, abs(v).max(), radial.min(), angular.min(),
                      (np.exp(-s)*u).min(), cap, W[i]*px[i], -W[i]*px[i]*p[i],
                      u[-1]*np.exp(-s[-1]), p[-1]*np.exp(-s[-1])])
        if j < steps:
            y = grid.step(y, dt)
    t, speed, radial, angular, raw, cap, flux, energy, equator, field = np.array(trace).T
    error = cap-cap[0]-cumulative_simpson(flux, x=t, initial=0.)
    return dict(n=n, tilt=max(speed), radial=min(radial), angular=min(angular),
                raw=min(raw), balance=max(abs(error)), cap_change=cap[-1]-cap[0],
                outward=max(energy), inward=min(energy), last=equator[-1],
                max_field=max(abs(field)))


if __name__ == "__main__":
    for size in (128, 256, 512):
        print({k: float(v) for k, v in check(size).items()})
