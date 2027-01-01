"""Axis curvature and marginal-orbit optics from the #444 continuation bounds."""
from fractions import Fraction as Q

from . import vortex_continuation as cont


def coefficient(q):
    """K times remaining proper time to the fourth, with 2q + 3p = 1."""
    p = (1-2*q)/3
    return 4*(2*q*q*(1-q)**2+3*p*p*(1-p)**2+q**4+6*p*p*q*q+3*p**4)


def power_two(x):
    """Outward rational bounds for 2**x on [0,1], via log(2)=2 atanh(1/3)."""
    if not 0 <= x <= 1:
        raise ValueError("exponent outside [0,1]")
    n = 12
    lo = 2*sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(n))
    hi = lo+Q(9, 4*(2*n+1)*3**(2*n+1))

    def series(y):
        value = term = Q(1)
        for k in range(1, n+1):
            term *= y/k
            value += term
        return value, term

    low, _ = series(x*lo)
    high, last = series(x*hi)
    return low, high+last/n  # tail ratio at most 1/(n+1)


def bounds(data, case):
    """Validate the rational initial data before using the two signed rate limits."""
    if case not in (0, 1) or not all(v > 0 for v in cont.margins(case).values()):
        raise ValueError("continuation inequalities")
    if cont.certificate(data, case)["slack"] <= 0:
        raise ValueError("initial constraints")
    w, r = data["velocities"][1:3]
    a, b = -Q(w[0]), -Q(r[0])
    err = cont.EPS/cont.DECAY
    wall = cont.potentials(case, True)[0]/2
    # v_w' = -P/2 + remainder, v_r' = P/2 + remainder, P >= 0.
    lower_a, upper_a = a-err, a+wall+err
    lower_b, upper_b = b-wall-err, b+err
    q0 = lower_a/(2*lower_a+3*upper_b)
    q1 = upper_a/(2*upper_a+3*lower_b)
    # The only interior extremum is the isotropic minimum q=1/5.
    vals = [coefficient(q0), coefficient(q1)]
    if q0 <= Q(1, 5) <= q1:
        vals.append(coefficient(Q(1, 5)))
    return dict(transverse=(q0, q1), sphere=((1-2*q1)/3, (1-2*q0)/3),
                curvature=(min(vals), max(vals)),
                frequency=(power_two(q0/(1-q0))[0], power_two(q1/(1-q1))[1]))
