"""Rational bounds for the homogeneous belt and for outgoing rays at a round tip.

The geometric arguments and the parameter box are in docs/vortex_visibility.md.
"""
from fractions import Fraction as Q
from math import comb, factorial

from .vortex_tail import K

S_MAX = Q(".00015")
SN_MAX = Q(".0000013")
RATE = Q(".24")
DECAY = 4*RATE


def belt_scale_squared(data, slow):
    """Check the inputs used from a constrained #445 or #446 core, before rounding."""
    q = [Q(row[0]) for row in data["positions"]]
    v = [Q(row[0]) for row in data["velocities"]]
    t = Q(data["T"])
    d = -v[1]-3*v[2]
    if not (t > 0 and d > 0 and 0 < q[0] == q[1] <= Q(".2")
            and abs(q[5]) <= Q(".25") and abs(q[6]) <= 7 and abs(q[7]) <= Q(".5")):
        raise ValueError("outside belt data bounds")
    scale2 = t/(512*d*d) if slow else (t/d)**2
    if scale2 > S_MAX**2 or scale2*q[0]**2 > SN_MAX**2:
        raise ValueError("outside belt clock bounds")
    return scale2


def integral(degree, rate):
    """Integral of (1+l)^degree exp(-rate*l) on the positive half-line."""
    return sum(comb(degree, j)*factorial(j)/rate**(j+1) for j in range(degree+1))


def belt_bounds():
    """Upper bounds on changes, with the initial scalar rate bounded separately."""
    z, h = SN_MAX**2, S_MAX**2
    g, phi, j = Q(".25"), Q(7), Q(2)
    alpha, m, hc = 3*10**6, 3, Q(".024")
    vortex = g*g+Q(".00005")
    vacuum = z*(1+alpha*vortex**2)
    winding = h*g*g
    wall = z*(Q(".00029")+K*j*j)
    mass = K*z*3*phi*phi
    vector = K*Q("1e-8")**2
    # Allow both sigma and intrinsic curvature, also in the initial constraint.
    budget = vacuum+winding+wall+mass+vector+10*z
    cost = integral(4, DECAY)
    return dict(initial_phi_squared=2*(Q(10, 16)+budget)/K,
                metric=budget*cost,
                vortex=(h*g+4*alpha*z*vortex*g)*cost,
                scalar=z*(3*phi+hc*j)*cost,
                weighted_momentum=m*z*j*integral(1, DECAY-Q(".5")),
                displacement=m*Q("1e-8")*2,
                lifetime=S_MAX/DECAY, proper=SN_MAX/(5*RATE))


def ray_bounds():
    """Bounds at lambda=3/4 in the late disk, for d <= T_entry <= 1e-19."""
    d = Q("1e-19")
    low, high = Q("1.05"), Q("1.48")
    # x=3d/4, low*d/4 <= T <= high*d/4
    y = Q(9, 4)*d/(Q(".001")*low)
    variation = Q(".0004")*y/(1-y)
    radial = 2*Q(".0004")*y/(1-y)*high/3
    velocity = Q(".00022")*y/(1-y)
    return dict(y=y, scaled_outgoing=-low+high/3+radial+velocity,
                area_factor=Q(3, 16)*high/(1-variation))
