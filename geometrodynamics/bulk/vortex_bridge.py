"""Conditional high-order estimate from b/2 to the #444 entry slice."""

from fractions import Fraction as Q

from .vortex_continuation import B, BT, VOL
from .vortex_tail import Cap, DELTA, K

FIRST = 5
STRETCH = 16
D_MIN = Q("1.08")
POS = tuple(Q(x, 10000) for x in (90, 45, 45, 45, 45, 45, 70, 16))
VEL = (*POS[:-1], Q(".0001"))


def variation(x):
    """p=3 variation of exp with unit constant, using a geometric bound after order two."""
    a = 24*x
    if not 0 <= a < 3:
        raise ValueError("exponent variation")
    return x*(1+a/(2*(1-a/3)))


def bridge_margins():
    # z = x²/(0.016 T). Caps below use the #443 convention a*DELTA/n^p.
    k, D = FIRST, D_MIN
    s, w, r, chi, A, G, phi, pi = POS
    vs, vw, vr, vc, va, vg, vp, vb = VEL
    t, eps = Q(".00008"), Q(".005")
    E = variation(2*s+6*r)
    j = t*pi+Q(".024")*phi
    # P <= .65, U|J| <= 24 and U <= 230.
    wall = Q(".65")*E+(1+24*E)*K*(48*j+24*230*j*j)
    pull = Q(".024")*(24*E+(1+24*E)*230*j)

    def cap(c, a):
        return Cap(c, a/DELTA)

    def cost(x):
        return x.b*DELTA

    def exp(a):
        return cap(1, variation(a))

    def deriv(a):
        return cap(2*a, 2*a)

    def dot(a, b):
        return (deriv(a)*deriv(b)).shift()

    vol, mix = w+3*r, vw+3*vr
    vector = Q(1, 4)*exp(6*r)*(1200*cap(Q(".00006"), vb)*cap(Q(".00006"), vb)
                                +Q(".01")*dot(pi, pi))
    # T exp(-2w) <= 1.3, b.c. uses A as the regular A_theta/x².
    mag = cap(Q("1.2"), 4*A)
    gx = cap(Q(".25"), 3*G)
    va2 = cap(Q(".15"), va)*cap(Q(".15"), va)
    vg2 = cap(Q(".02"), vg)*cap(Q(".02"), vg)
    field = Q("1.3")*exp(2*w)*(t*mag*mag+Q(".016")*va2.shift())
    lapse = t*t*exp(2*s)
    g, ph = cap(Q(".25"), G), cap(7, phi)
    vortex = Cap(Q(".00005"))+Q(".016")*t*(g*g).shift()
    vacuum = lapse*(Cap(1)+10**7*vortex*vortex)
    wind = exp(2*s+2*w)
    winding = t*t*wind*g*g
    grad = t*t*gx*gx
    kinetic = Q(".016")*t*vg2.shift()
    mass = 3*lapse*ph*ph
    curve, trig = Q(".00001")*exp(2*s+2*r), exp(2*chi)
    sigma = Q(3, 2)*curve*(Cap(1)+trig)
    wr = (eps*(deriv(w+vol)+dot(w, vol))+vacuum+field+winding+mass+K*vector)
    rr = (eps*(deriv(r)+dot(r, vol))+vacuum+field+sigma+2*curve+mass+K*vector)
    sr = (vacuum+field+3*eps*dot(chi, chi)+wr+3*rr
          +eps*(2*deriv(w)+dot(w, w)+3*dot(r, r)+dot(phi, phi))
          +grad+kinetic+mass+K*vector)
    drop = cap(variation(2*s+2*w), variation(2*s+2*w))
    small = (sr, wr, rr, eps*(deriv(chi)+dot(chi, vol))+2*curve*trig,
             eps*(3*deriv(A)+deriv(vol)*mag),
             eps*(3*deriv(G)+deriv(vol)*gx+drop*g)+4*10**7*lapse*vortex*g,
             eps*(deriv(phi)+dot(phi, vol))+3*lapse*ph,
             eps*(deriv(pi)+dot(pi, vol))+9*t*exp(2*s)*cap(Q(".3"), j))

    # Costs divided by D. Use |v_r|/D <= .41 and |v_w|/D <= .35.
    def common(rate, b):
        return rate*mix+8*b*mix/D

    time = (3*(Q(".41")*vw+Q("1.17")*vr+8*vr*(vr+vw)/D)
            +3*(Q(".71")*vc+4*vc**2/D)+K*(Q("1.06")*vp+4*vp**2/D),
            common(Q(".35"), vw), common(Q(".41"), vr), common(Q(".71"), vc),
            common(Q(".15"), va), common(Q(".02"), vg),
            common(Q("1.06"), vp), common(Q(".00006"), vb))
    powers = (wall, wall/2, wall/2, 0, 0, 0, pull, 0)
    damping = (k+1, k, k, k, k-Q(".7"), k, k, k)
    # v_Pi has extra damping v_w-3v_r >= 0. Bare f_xx costs 4 eps n POS.
    accel = [d*b-tm-(Q(p)/k+cost(rem)+4*eps*k*a)/D
             for d, b, tm, p, rem, a in zip(damping, VEL, time, powers, small, POS)]
    position = [D*(k-int(i == 7))*a-k*b for i, (a, b) in enumerate(zip(POS, VEL))]
    end = [STRETCH**k*b-a for b, a in zip(B, POS)]
    end += [STRETCH**k*b-a for b, a in zip((*B[:-1], BT), VEL)]
    end.append(STRETCH**k*VOL-mix)
    return dict(position=min(position), velocity=min(accel), entry=min(end))


def usage(T, q, v, hc, q2):
    """Box occupancy on a sample, given #444 arrays (including electric scaling)."""
    import numpy as np

    s, w, r, _, A, G, phi, pi = q[:, 0]
    _, wt, rt, ct, At, Gt, pt, bt = v[:, 0]
    D = -wt-3*rt
    if not D > 0 or wt-3*rt < 0 or not T > 0:
        raise ValueError("outside contracting interval")
    R = T*np.exp(-3*r)
    U = (R*np.exp(s))**2
    J = pi-hc*phi
    n = np.arange(1, q.shape[1])
    factor = float(STRETCH)**n
    return dict(lapse=np.exp(s), clock=T/.00008, rate=1.08/D, W=abs(wt)/(.35*D), R=abs(rt)/(.41*D),
                chi=abs(ct)/(.71*D), phi=abs(pt)/(1.06*D),
                A=abs(At)/.15, G=abs(Gt)/.02, electric=abs(bt)/.00006,
                field=max(abs(A)/.6, abs(G)/.25, abs(phi)/7, abs(J)/.3),
                U=U/230, J=U*abs(J)/24, wall=U*(4*q2+float(K)*J**2)/.65,
                vector=R**2/1200, gradient=R**2*T/.016/.01,
                gauge=T*np.exp(-2*w)/1.3, curvature=(T*np.exp(s-r))**2/.00001,
                positions=np.max(abs(q[:, 1:])*factor*n**3/np.array(POS, float)[:, None]),
                velocities=np.max(abs(v[:, 1:])*factor*n**2/np.array(VEL, float)[:, None]))
