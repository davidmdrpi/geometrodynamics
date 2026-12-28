"""Absolute radial coefficient bounds for the coupled disk. See docs/vortex_tail.md."""

from dataclasses import dataclass
from fractions import Fraction as Q

import numpy as np

RHO, DELTA = Q(1, 1000), Q(1, 4000)
T_MAX, D_MIN = Q(1, 10**19), Q(99, 100)
WEIGHTS = (3, 1, 1, 1, 1, 1, 2, 1)
NAMES = ("s", "w", "r", "chi", "A", "G", "phi", "Pi")
FIRST = 9
K, HC = Q(3, 16), Q(36, 1000)


@dataclass(frozen=True)
class Cap:
    """|f_0| <= c, |f_n| <= b delta/n^p. Default products use p=2."""

    c: Q
    b: Q = 0

    def __post_init__(self):
        if (not all(isinstance(x, (int, Q)) for x in (self.c, self.b))
                or min(self.c, self.b) < 0):
            raise ValueError("nonnegative rational caps required")

    def __add__(self, other):
        return Cap(self.c+other.c, self.b+other.b)

    def __mul__(self, other):
        if isinstance(other, Cap):
            return product(self, other, 2)
        return Cap(self.c*other, self.b*other)

    __rmul__ = __mul__

    def shift(self):
        """Multiply by y at p=2."""
        return Cap(0, max(self.c/DELTA, 4*self.b))


def product(a, b, p):
    convolution = {2: 8, 3: 24}[p]
    return Cap(a.c*b.c, a.c*b.b+a.b*b.c+convolution*DELTA*a.b*b.b)


def exp_cap(axis, variation):
    """p=3 exponential bound, valid also for complex phase."""
    if not 0 <= 24*DELTA*variation < 1:
        raise ValueError("exponential geometric series")
    return Cap(axis, axis*variation/(1-24*DELTA*variation))


def force_caps(first=FIRST):
    """Upper bounds on |F_in| n²/(weight_i delta), excluding bare f_xx for n >= first.

    H powers cancel termwise as detailed in the proof. Signs below are
    absolute values after simplifying the lapse equation algebraically.
    """
    if not isinstance(first, int) or first < 1:
        raise ValueError("positive first order required")
    t, eps = T_MAX, T_MAX/RHO
    # The wall and scalar pull keep p=3 until projection onto n >= 9.
    imbalance = Cap(Q(2, 5), 2*t+4*HC)
    potential = exp_cap(9, 24)
    wall = product(potential, Cap(4*Q(9, 1000)**2)+K*product(imbalance, imbalance, 3), 3)
    pull = HC*product(potential, imbalance, 3)

    # 2 d/dy and 2y d/dy of the positions (Pi variations divided by T).
    _, dw, dr, dc, dA, dG, dp, db = [Cap(4*DELTA*b, 4*b) for b in WEIGHTS]
    vol = dw+3*dr

    def dot(a, b):
        return eps*(a*b).shift()

    v = Cap(Q(41, 100), 1)
    time = 4*v
    unit, pt, bt = Cap(1, 1), Cap(2, 2), Cap(RHO, 1)
    vector = Q(1, 4)*exp_cap(225, 12)*(bt*bt+dot(db, db))
    A = G = Cap(100, 2)
    phi = Cap(100, 4)
    mag, gx = 2*A+dA.shift(), G+dG.shift()
    field = exp_cap(t*Q(1, 10**12), 4)*(mag*mag)+exp_cap(Q(1, 10**15), 4)*(unit*unit).shift()
    lapse = exp_cap(t*t, 12)
    vortex = Cap(1)+RHO*t*(G*G).shift()
    vacuum = lapse*(Cap(1)+10**7*vortex*vortex)
    wind = exp_cap(1, 16)
    winding = t*t*wind*G*G
    grad, kinetic = t*t*gx*gx, RHO*t*(unit*unit).shift()
    mass = 3*lapse*phi*phi
    curve, trig = exp_cap(Q(1, 10**24), 16), exp_cap(1, 4)
    sigma = Q(3, 2)*curve*(Cap(1)+trig)
    w_rem = (eps*(dw+vol)+dot(dw, vol)+Q(1, 2)*vacuum+Q(3, 4)*field
             +winding+K*Q(1, 4)*mass)
    r_rem = (eps*dr+dot(dr, vol)+Q(1, 2)*vacuum+Q(1, 4)*field
             +sigma+2*curve+K*Q(1, 4)*mass)
    s_rem = Q(1, 2)*(vacuum+Q(1, 2)*field+3*dot(dc, dc)+w_rem+3*r_rem
                     +2*eps*dw+dot(dw, dw)+3*dot(dr, dr)+grad+kinetic
                     +K*(Q(1, 2)*mass+dot(dp, dp)))
    # (wind-1)/y uses the p=3 bound before dropping the constant.
    dropped = Cap(DELTA*wind.b, wind.b)
    forces = (
        (6*v*v+Q(3, 2)*unit*unit+K*Q(1, 2)*pt*pt+K*Q(1, 4)*vector+s_rem).b+wall.b/first,
        (v*time+K*Q(3, 4)*vector+w_rem).b+wall.b/(2*first),
        (v*time+K*Q(1, 4)*vector+r_rem).b+wall.b/(2*first),
        (unit*time+eps*dc+dot(dc, vol)+Q(3, 2)*curve*trig).b,
        (unit*time+eps*(3*dA+vol*mag)).b,
        (unit*time+eps*(3*dG+vol*gx+dropped*G)+4*10**7*lapse*vortex*G).b,
        (pt*time+eps*dp+dot(vol, dp)+3*lapse*phi).b+pull.b/first,
        (bt*time+eps*db+dot(vol, db)+9*exp_cap(t, 12)*imbalance).b,
    )
    return tuple(value/b for value, b in zip(forces, WEIGHTS))


def inward_margins():
    """Lower bounds on inward speed divided by n times each face radius."""
    q = D_MIN*(FIRST-1)/FIRST-Q(1, 2)
    v = D_MIN-max(force_caps())/FIRST-8*T_MAX/RHO
    return q, v


def refined_margins(first=5):
    """Keep the extra damping for non-electric fields and cancel phi transport."""
    caps = force_caps(first)
    q = D_MIN*(first-1)/first-Q(1, 2)
    # In the phi equation -(vw+3vr)_0 v_phi,n = D v_phi,n exactly.
    # Remove its absolute cap 4*.41 and one extra D from the damping.
    costs = [c-D_MIN for c in caps[:6]]+[caps[6]-Q(164, 100), caps[7]]
    return q, D_MIN-max(costs)/first-8*T_MAX/RHO


def feedback_matrix(A, G):
    """Map scaled q_9 into F_8, omitting the common T/rho."""
    m = FIRST
    a = np.eye(8)*4*m*m
    a[0, 0], a[0, 2] = 2*m*(2*m-1), -6*m
    a[1, 1], a[1, 2] = 2*m*(2*m+1), 6*m
    a[4, 4] = a[5, 5] = 4*m*(m+1)
    a[4, 1:3] = [-4*m*A, 12*m*A]
    a[5, :3] = [-2*G, (2*m+2)*G, 6*m*G]
    return a


def feedback_bound():
    """Weighted maximum row is A at |A_0|=100H, using T H <= T_MAX."""
    return T_MAX/RHO*2*DELTA/FIRST**3*(4*FIRST*(FIRST+1)+16*FIRST*100)
