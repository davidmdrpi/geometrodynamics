"""Regular null contractions on meridional sections of the round vortex metric.

The null vector has unit local time component. Values are multiplied by b².
See docs/induced_null.md for the polar limit and the observer choice.
"""
from dataclasses import dataclass

import numpy as np

from .smooth_neck import GRAVITY


def sections(a, c):
    """From b² Hess_k R/R and b² Hess_k W/W to Ricci(4), Ricci(6), Weyl(6→5)."""
    return -2*a, -3*a-c, .75*(a-c)


@dataclass(frozen=True)
class Axis:
    b: float
    lapse: float
    sphere: float
    circle: float
    magnetic: float
    gradient: float
    mass: float
    wound: float = 0.

    @classmethod
    def vortex(cls, p, shift=0., cutoff=3e-5):
        """Empty reference jets in proper distance. Only the physical B gets shifted."""
        b = p["b"]
        f = p["fields"](np.array([cutoff*b]))
        B, dg, U, chi = (float(f[k][0]) for k in ("B", "dg", "U", "chi"))
        pull = (f["Lambda"]+U)/2
        three, two = 2*p["q2"]/b**6, B**2/4
        n2 = (three+two-pull)/2
        r2 = ((2-f["wound"]*np.sin(chi)**2)/b**2-pull-three+two)/2
        w3 = -(pull-three+3*two+dg**2)-n2-3*r2
        return cls(b, p["lapse"], r2, w3-n2, B*(1+shift), dg, p["mass_vector"], f["wound"])

    def read(self, y, v, acc, xx):
        """Untransformed log deviations, conformal rates, accelerations and xx at x=0."""
        s, w, r = y[:3]
        st, wt, rt = v[:3]
        lapse2 = self.lapse**2
        scale = self.b**2*np.exp(-2*s)
        a = scale*(self.sphere+(acc[2]+rt**2+xx[2]-2*st*rt)/lapse2)
        c = scale*(self.circle+(acc[1]+wt**2+3*xx[1]-2*xx[0]-2*st*wt)/lapse2)
        # The momentum flux vanishes by parity here. Both packet potentials
        # drop out of T_kk. A_theta changes by W_ref² z and g by W_ref f.
        matter = scale*((self.magnetic+2*y[4])**2*np.exp(-2*w)
                        + (self.gradient+y[5])**2 + self.wound*v[3]**2/lapse2
                        + GRAVITY/lapse2*(v[6]**2+v[7]**2/(self.mass**2*(self.b*np.exp(r))**6)))
        return (*sections(a, c), matter)

    def tensor(self, s, st, rt, rate, acceleration, xx):
        """Derivative of C per unit normal component of the tensor harmonic."""
        return (self.b/self.lapse)**2*np.exp(-2*s)*(acceleration+xx+2*(rt-st)*rate)
