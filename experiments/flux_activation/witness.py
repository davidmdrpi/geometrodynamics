"""Independent, explicit closed data. No equilibrium or branch fit in this replay."""
import json
from pathlib import Path

import numpy as np

from geometrodynamics.bulk.flux_activation import closed_slice
from .branch import static
from .launch import evolve

PARAMS = dict(period=.065872552984, wound=2.976083726, vacuum=.02277917665,
              vev2=.00004534666)


def background():
    a, b, e = 1/16, 1/5, 1/200
    F, L, v = PARAMS['wound'], PARAMS['vacuum'], np.sqrt(PARAMS['vev2'])
    tip = closed_slice(0., **PARAMS)

    def fields(x):
        sn, cs = np.sin(x/a), np.cos(x/a)
        z = sn**2
        data = closed_slice(z, **PARAMS)
        W, R, g, B = (data[k] for k in ("W", "R", "g", "B"))
        dW, dR, dg = cs, 2*b*e*sn*cs/a, v*cs/a
        U, dU, ddU = static.potential(g, v, 30.)
        one = np.ones_like(x)
        r, ux_r = dR/R, 2*b*e*cs**2/(a*a*R)
        rr = 2*b*e*(1-2*z)/(a*a*R)
        H = .00028/R**6
        # Full bare accelerations in the variables S,U,V,chi,z,f,phi,Pi.
        # The spatially uniform B is valid initial data but is not static.
        acc = np.zeros((8, len(x)))
        acc[1] = -1/a**2+3*ux_r+(L+U-H)/2+.75*B**2+v*v/a**2
        acc[2] = rr+ux_r+2*r*r+(L+U+H)/2+(F-2)/R**2-B**2/4
        acc[0] = (L+U-H+B**2/2+dg**2-acc[1]-3*acc[2]-1/a**2+3*rr)/2
        acc[4] = 6*B*b*e*cs/(a*a*R)
        acc[5] = v/a*(-2/a**2+3*ux_r+450*cs**2)
        return dict(N=one, W=W, R=R, dN=0*one, dW=dW, ddW=-W/a**2, dR=dR,
                    chi=one*np.pi/2, dchi=0*one, wound=F, Lambda=L, B=B*one,
                    H=np.sqrt(2*H), g=g, dg=dg, U=U, dU=dU, ddU=ddU,
                    acceleration=acc, hamiltonian=data['C'])

    return dict(b=b, end=a*np.pi/2, lapse=1., mass=30., vev=v, fields=fields,
                q2=.00007, mass_vector=2.6635932337769965, analytic_axis=True,
                scale=2*float(tip['C'])/3)


def run():
    p = background()
    tip = closed_slice(0., **PARAMS)
    f = tip['tip_fraction']
    times = (.000125, .00025, .0005, .001, .002, .005, .01, .02)
    rows = [evolve(p, n, f, sign, times) for n in (24, 48) for sign in (-1, 1)]
    return dict(parameters=PARAMS, positive_Pi_jerk=tip['tip_jerk'], fraction=f, rows=rows)


if __name__ == '__main__':
    Path(__file__).with_suffix('.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
