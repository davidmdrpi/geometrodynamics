"""Exact initial-data construction on the round two-axis cover.

The fixed magnetic half period is ∫ BW dl. The sign below belongs to
the separate massive electric field, not to this supporting flux.
"""
from fractions import Fraction as Q

import numpy as np

from .smooth_neck import GRAVITY


def margins():
    """Rational bounds on C and -A at all parameter values in the report."""
    a, b, e = Q(1, 16), Q(1, 5), Q(1, 200)
    q2, vev2 = Q(7, 100000), Q(46, 1000000)
    low_B, high_B = Q(".0658")/a**2, Q(".066")/a**2
    low_F, high_F = Q("2.97"), Q("2.98")
    potential = 30**2*vev2/8
    vacuum = Q(".024")
    flux = 2*q2/b**6
    # z = sin²(l/a) lies in [0,1], z(1-z) <= 1/4 and R >= b.
    C = (1/a**2-3*(4*e+e**2)/a**2+(3-3*high_F/2)/b**2-vacuum-flux
         -high_B**2/2-vev2/a**2-potential)
    low = low_B**2/4-4*e/a**2-(high_F-2)/b**2-(vacuum+potential)/2-flux
    high = high_B**2/4-4*e/a**2-(low_F-2)/b**2-flux
    return C, low, high


def closed_slice(z, *, period, wound, vacuum, vev2, sign=1):
    """Momentarily static geometry with zero tip acceleration, M=30 and q²=7e-5.

    Return profiles in z=sin²(l/a), including the signed third derivative
    of log R at the axis. Proper time agrees with conformal time initially.
    """
    z = np.asarray(z)
    if (not np.all((z >= 0) & (z <= 1)) or sign not in (-1, 1)
            or not .0658 <= period <= .066 or not 2.97 <= wound <= 2.98
            or not 0 <= vacuum <= .024 or not 0 < vev2 <= .000046):
        raise ValueError("outside the construction")
    a, b, e, q2 = 1/16, 1/5, 1/200, .00007
    B = period/a**2
    G = 1+e*z
    R = b*G
    U0 = 30**2*vev2/8
    bend = (2*e*(2-3*z)/G+4*e**2*z*(1-z)/G**2)/a**2
    C = (1/a**2-3*bend+(3-1.5*wound)/R**2-vacuum-2*q2/R**6
         -B**2/2-.5*vev2*(2-z)/a**2-U0*(1-z)**2)
    D = B**2/4-4*e/a**2-(wound-2)/b**2-(vacuum+U0)/2-2*q2/b**6
    C0 = (1/a**2-12*e/a**2+(3-1.5*wound)/b**2-vacuum-2*q2/b**6
          -B**2/2-vev2/a**2-U0)
    Pi = sign*b**3*np.sqrt(2*D/GRAVITY)
    scalar_rate = np.sqrt(2*(C-D/G**6)/GRAVITY)
    h = np.sqrt(8*q2)
    return dict(R=R, W=a*np.sqrt(z), g=np.sqrt(vev2*z), B=B, C=C, D=D, Pi=Pi,
                scalar_rate=scalar_rate, tip_fraction=D/C0,
                tip_jerk=-sign*2*h/b**3*np.sqrt(D*(C0-D)))
