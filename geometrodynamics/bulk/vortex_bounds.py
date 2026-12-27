"""Regular-axis forcing of the two vortex focus invariants.

Primes mean T d/dt. All formulas are local to the round regular axis.
See docs/vortex_bounds.md for the continuum hypotheses of the tail bound.
"""

from dataclasses import dataclass

import numpy as np

from geometrodynamics.waves.vortex_packet import K, MU, pull


@dataclass(frozen=True)
class Axis:
    b: float
    lapse: float
    Q: float
    m: float
    c: float
    F: float
    chi: float
    magnetic: float
    winding: float
    potential: float

    @classmethod
    def background(cls, p):
        # The static BVP supplies its limiting data at its first regular point.
        g = p["fields"](np.zeros(1))
        Q = np.sqrt(p["q2"])
        return cls(p["b"], p["lapse"], Q, p["mass_vector"], pull(p)/(2*Q),
                   g["wound"], g["chi"][0], p["lapse"]*g["B"][0], g["dg"][0], g["Lambda"]+g["U"][0])

    @property
    def alpha(self):
        return np.sqrt(K)/(2*self.Q)


def invariants(du, dr, E, dE, P, c):
    B = -(du+dr)
    I = du**2+P*(1+E**2)/4+dE**2/(4*c**2)
    return B, I


def balance(du, E, dE, P, c, W, R, J, slip=0.):
    """B' and I'. slip = S' - u' vanishes on a regular continuum axis."""
    return -(W+R), 2*du*W+dE*J/(2*c*c)+slip*P*(1+E**2)/2


def evaluate(a, y, v, xx, acc):
    """Column-wise background-subtracted axis equations, initialized at b/16.

    Each array has shape (8, samples). W, R and J below are acceleration
    remainders, not differences of large total accelerations. Separately
    compare to the acceleration actually used by the integrator.
    """
    s, w, r, chi, z, psi, phi, pi = y
    st, wt, rt, _, _, _, phit, pit = v
    _, wxx, rxx, _, _, _, phixx, pixx = xx
    N, radius = a.lapse*np.exp(s), a.b*np.exp(r)
    alpha, c, hc = a.alpha, a.c, 2*a.Q*a.c
    T = np.exp(w-w[0]+3*(r-r[0]))/(-rt[0])
    du, dr, E, dE = T*wt, T*rt, alpha*(pi-hc*phi), alpha*T*(pit-hc*phit)
    Y = np.sqrt(K)*T*pit/(a.m*radius**3)
    P = (2*a.Q*N*T/radius**3)**2
    B, I = invariants(du, dr, E, dE, P, c)
    A = np.sqrt(I)
    s0 = a.lapse**2
    offset = 2*a.Q**2*s0/a.b**6
    D = a.potential*(N**2-s0)/2
    field = np.exp(-2*w)*(a.magnetic+2*a.lapse*z)**2
    M = field-a.magnetic**2
    winding = s0*(a.winding+psi)**2
    V = winding-s0*a.winding**2
    G = ((N/radius)**2*(a.F*np.sin(a.chi+chi)**2-2)
         - s0/a.b**2*(a.F*np.sin(a.chi)**2-2))
    U = K*MU*N**2*phi**2/4
    W = T**2*(3*(wxx+rxx)+offset+D+.75*M+V+U)+.75*Y**2
    R = T**2*(2*rxx-offset+D-.25*M+G+U)-.25*Y**2
    J = (2*alpha*T**2*(pixx-hc*phixx)+6*dr*alpha*T*pit
         + (T*N)**2*(alpha*hc*MU*phi-a.m**2*E))
    # Componentwise upper bounds on 2|W| + |R| + |J|/(2c).
    spatial = (6*abs(wxx)+8*abs(rxx)+alpha/c*(abs(pixx)+hc*abs(phixx))
               + 1.75*field+2*winding)
    flux_jet = 2*np.sqrt(K)/a.m*abs(pixx)
    static = (3*offset+1.5*abs(a.potential)*(N**2+s0)
              + 1.75*a.magnetic**2+2*s0*a.winding**2
              + (2+abs(a.F))*((N/radius)**2+s0/a.b**2))
    masses = .75*K*MU*phi**2+(alpha*hc*MU*abs(phi)+a.m**2*abs(E))/(2*c)
    terms = np.array([T**2*spatial, T**2*static, (T*N)**2*masses, 1.75*Y**2,
                      3*abs(dr*alpha*T*pit)/c])
    slip = T*(st-wt)
    dB, dI = balance(du, E, dE, P, c, W, R, J, slip)
    # Independent projection. The discrepancy includes derivative truncation,
    # extrapolation of products and departures from exact axis regularity.
    harmonic = T**2*(acc+v*(wt+3*rt))
    wall = P*(1+E**2)/2
    dw = harmonic[1]+wall-W
    dsphere = harmonic[2]-wall-R
    de = alpha*(harmonic[7]-hc*harmonic[6])+c*c*P*E-J
    numerical = 2*abs(dw)+abs(dsphere)+abs(de)/(2*c)+abs(slip)*A
    force = 2*abs(W)+abs(R)+abs(J)/(2*c)
    if not np.all(force <= terms.sum(axis=0)*(1+1e-12)):
        raise ArithmeticError("source majorant violated")
    return dict(T=T, N=N, radius=radius, du=du, dr=dr, E=E, Y=Y, phi=phi,
                B=B, I=I, A=A, dB=dB, dI=dI, W=W, R=R, J=J, force=force,
                TG=T*spatial, TH=T*flux_jet, terms=terms, numerical=numerical)


@dataclass(frozen=True)
class Envelope:
    """Hypotheses on an unobserved future, not inferred from finite samples."""

    spatial: float = 100.
    flux: float = 1e-5
    growth: float = .05
    rate: float = .1
    norm: float = 1.


def tail(a, start, env=Envelope()):
    """Analytic L¹ estimates conditional on the two spatial envelopes.

    The same floor d is used for -w' and -r'. Moments below integrate a
    linear or squared linear function against exp(-k lambda) on [0,infinity).
    """
    d, L, gamma = env.rate, env.norm, env.growth
    if not (0 <= gamma < d and L > 0 and min(env.spatial, env.flux) >= 0):
        raise ValueError("invalid or nonintegrable envelope")
    T, N, R = (start[key] for key in ("T", "N", "radius"))
    if min(T, N, R) <= 0 or not np.isfinite(list(start.values())).all():
        raise ValueError("invalid initial data")

    def linear(k, x, slope):
        return x/k+slope/k**2

    def square(k, x, slope):
        return x*x/k+2*x*slope/k**2+2*slope**2/k**3

    # Y = sqrt(kappa) Pi'/(m R^3) has damping at least 3d.
    D = T/R**3
    e0, e1 = abs(start["E"]), 2*a.c*L
    impulse = (D*env.flux/(d-gamma)
               + 2*a.Q*a.m*D*T*N**2*linear(7*d, e0, e1))
    ymax = abs(start["Y"])+impulse
    mixing = a.m/(2*a.Q*a.c)*R**3*ymax
    # sqrt(kappa) |phi| <= f0 + f1 lambda.
    f0 = np.sqrt(K)*abs(start["phi"])+mixing/(3*d)
    f1 = 2*L
    static = (6*a.Q**2*a.lapse**2/a.b**6+1.5*abs(a.potential)*(N**2+a.lapse**2)
              + 1.75*a.magnetic**2+2*a.lapse**2*a.winding**2
              + (2+abs(a.F))*(N**2/R**2+a.lapse**2/a.b**2))
    masses = (.75*MU*square(10*d, f0, f1)+.5*MU*linear(10*d, f0, f1)
              + a.m**2/(2*a.c)*linear(10*d, e0, e1))
    costs = dict(spatial=T*env.spatial/(4*d-gamma), static=T*T*static/(8*d),
                 masses=(T*N)**2*masses, kinetic=1.75*ymax**2/(3*d), mixing=mixing)
    total = sum(costs.values())
    inward = start["B"]-start["A"]-total
    transverse = -start["du"]-total/2
    norm = start["A"]+total
    passed = bool(min(inward, transverse) > d and norm < L)
    return dict(costs=costs, total=total, Y_bound=ymax, inward=inward,
                transverse=transverse, norm=norm, closes=passed)
