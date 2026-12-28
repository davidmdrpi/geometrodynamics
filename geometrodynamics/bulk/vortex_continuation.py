"""Exact inequalities for a contracting round germ. See docs/vortex_continuation.md."""

from fractions import Fraction as Q

from .vortex_tail import K, RHO, T_MAX

# Entries are in the order of Disk. Electric velocity has a separate decay bound.
B = tuple(Q(i, 10**6) for i in (600, 100, 100, 180, 80, 80, 350, 200))
VOL, BT = Q("0.00022"), Q("1e-10")
D, DECAY, EPS = Q("1.05"), Q(".25"), Q("1e-12")
HC = Q(".024")
# Upper bounds on (T N/R³)² and |Pi-h_c phi| at entry.
CASES = ((Q(".00015"), Q(".14")), (Q(7), Q(".002")))


def small_terms():
    """p=2 norm, after extracting exp(-xi/4). Includes the constant coefficient.

    Products cost 10, a shift costs 4. Treat bare second derivatives
    separately, with an extra factor n+1 on their bounds.
    """
    t, eps = T_MAX, T_MAX/RHO
    d = 2*max(B)
    vol = 4*d
    mag, gx = 200+4*d, 100+4*d
    dot = 4*10*eps*d*vol
    field = 100*(t*Q("1e-12")*mag**2+4*Q("1e-15")*Q(".04")**2)
    vector = Q(225, 4)*10*(10*BT**2+4*10*eps*d**2)
    vortex = 1+4*10*RHO*t*100**2
    vacuum = 10*t*t*(1+10**8*vortex**2)
    winding = 100*t*t*100**2
    grad = 10*t*t*gx**2
    kinetic = 4*10*RHO*t*Q(".02")**2
    mass = 300*t*t*100**2
    curve = Q("1e-24")
    sigma = 30*curve
    w = eps*(d+vol)+dot+vacuum+field+winding+mass+vector
    r = eps*d+dot+vacuum+field+sigma+2*curve+mass+vector
    s = vacuum+field+3*dot+w+3*r+2*eps*d+4*dot+grad+kinetic+mass+vector+dot
    wind_drop = 4*max(B)/(1-24*4*max(B))
    first = (s, w, r, eps*d+dot+15*curve,
             eps*(3*d+10*vol*mag),
             eps*(3*d+10*vol*gx+10*wind_drop*100)+4*10**7*100*t*t*vortex*100,
             eps*d+dot+3000*t*t, eps*d+dot+90*t)
    return tuple(z+4*eps*max(B) for z in first)


def potentials(case, integral):
    """Constant and p=3 variations of wall and scalar pull, supremum or integral."""
    u, j = CASES[case]
    rate = Q(".96")
    a, b, c = ((1/rate, 1/rate**2, 2/rate**3) if integral
               else (1, 1/(2*rate), 1/rate**2))
    h = Q(".034")
    mean = u*(j*a+h*b)
    wall = u*(Q(".00029")*a+K*(j*j*a+2*j*h*b+h*h*c))
    pull = HC*mean
    z = 2*B[0]+6*B[2]
    e = z/(1-24*z)
    f = HC*B[6]+T_MAX*B[7]
    return (wall, pull, e*wall+(1+24*e)*K*(2*f*mean+24*f*f*u*a),
            e*pull+(1+24*e)*HC*f*u*a)


def margins(case):
    """Positive slacks imply continuation at every cutoff and in the analytic limit."""
    wall, pull, dw, _ = potentials(case, True)
    _, _, high, scalar = potentials(case, False)
    error = EPS/DECAY
    drift = wall/2+error
    # n>=1. After multiplying by n², divide by n for the damping test.
    s, w, r, chi, A, G, phi, pi = B
    m = Q(".37")
    mix = 4*w
    lapse = (3*(m*mix+8*r*(w+r))+3*(2*Q(".76")*chi+8*chi**2)/2
             +K*(2*Q("1.4")*phi+8*phi**2)/2)
    # r*(w+r) has linear part m*(w+3r) in the absolute majorant.
    return dict(
        small=EPS-max(small_terms()),
        axis=Q(".004")-drift,
        contraction=Q("1.10")-4*drift-D,
        sigma=Q(".01")-error,
        scalar=Q(".06")-pull-error,
        imbalance=Q(".034")-HC*Q("1.4")-T_MAX*BT,
        gauge=Q(".48")*Q(".04")-EPS,
        electric_axis=(Q(".35")-DECAY)*BT-EPS,
        electric_velocity=(D+Q(".35")-DECAY)*BT-9*mix*BT-2*EPS,
        electric_position=pi-Q(".0001")-BT/DECAY,
        electric_higher=D*pi/2-BT,
        positions=D-1,
        volume_first=VOL-Q(".00016")-dw-8*error,
        volume_higher=D*VOL-8*VOL**2-high-12*EPS,
        metric=D*w-m*VOL-8*w*VOL-high/2-2*EPS,
        lapse=2*D*s-lapse-high-2*EPS,
        angle=D*chi-Q(".76")*VOL-8*chi*VOL-2*EPS,
        potential=(D+Q(".48"))*A-Q(".04")*mix-8*A*mix-2*EPS,
        winding=D*G-Q(".02")*VOL-8*G*VOL-2*EPS,
        packet=D*phi-Q("1.4")*VOL-8*phi*VOL-scalar-2*EPS,
    )


def certificate(data, case):
    """Prove entry for a polynomial centre plus two analytic velocity corrections.

    Polynomial products here are full convolutions of rational coefficients.
    The only series replacement in the main residual is exp(z) through z^4.
    Smaller terms are bounded together in docs/vortex_continuation.md.
    """
    import numpy as np

    def require(condition, name):
        if not condition:
            raise ValueError(name)

    def parse(key):
        rows = [[Q(x) for x in row] for row in data[key]]
        require(len(rows) == 8 and all(len(row) == 5 for row in rows), "degree-four centre")
        return np.array([row+[Q(0)]*20 for row in rows], dtype=object)

    def norm(a):
        return sum(abs(x)*4**i for i, x in enumerate(a))

    def mul(a, b):
        c = np.convolve(a, b)
        require(not any(c[25:]), "polynomial overflow")
        return c[:25]

    q, v = parse("positions"), parse("velocities")
    t = Q(data["T"])
    N, W, R = q[:3, 0]
    u, j = CASES[case]
    h, F = Q(".023664319132398467"), Q("2.976083726075489")
    tol = Q("1e-12")
    U = (t*N/R**3)**2
    require(N == W and 0 < N <= Q(".2") and R == Q(1, 10*2**19)
            and 0 < t <= T_MAX and t <= Q("1e-12")*N*N and t <= 15*R**3
            and U <= u, "axis geometry")
    require(abs(q[7, 0]-h*q[6, 0])+tol*abs(q[6, 0]) <= j
            and max(abs(q[4:7, 0])) <= 7, "axis matter")
    q[:3, 0] = Q(0)
    s, w, r, chi, A, G, phi, pi = q
    st, wt, rt, ct, At, Gt, pt, bt = v
    L = wt+3*rt
    require(st[0] == wt[0] and all(Q(".245") <= -x <= Q(".365") for x in (wt[0], rt[0]))
            and -L[0] >= Q("1.10") and abs(L[1]) <= Q(".00016"), "axis velocities")
    require(Q(".73") <= ct[0] <= Q(".749") and abs(At[0]) <= Q(".03")
            and abs(Gt[0]) <= Q(".01") and abs(pt[0]) <= Q("1.34")
            and abs(bt[0]) <= Q("1e-11"), "matter velocities")
    require(abs(pi[1]) <= Q(".0001"), "electric slope")
    # Euler derivative x d/dx, including the factor y in the momentum constraint.
    d = 2*np.arange(25)
    Z = w+3*r
    one = np.array([Q(1)]+[Q(0)]*24, dtype=object)
    J = t*pi-h*phi
    J[0] = pi[0]-h*phi[0]
    z = 2*s-6*r
    z2 = mul(z, z)
    exponential = one+z+z2/2+mul(z2, z)/6+mul(z2, z2)/24
    wall = U*mul(exponential, Q(".00028")*one+K*mul(J, J))
    C = mul(st, L)+3*mul(rt, rt+wt)-(wall+F*mul(ct, ct)+K*mul(pt, pt))/2
    M = (st-wt-d*L+mul(d*s, L)+mul(d*Z, st)-mul(d*w, wt)
         -3*mul(d*r, rt)-F*mul(d*chi, ct)-K*mul(d*phi, pt))
    require(all(4*norm(row[1:]) < Q(".006") and norm(d*row) < Q(".013")
                and norm(d*d*row) < Q(".07") for row in q), "position norms")
    require(max(norm(At), norm(Gt)) < Q(".05"), "gauge velocities")
    require(norm(bt) <= Q("1e-11") and norm(d*pi) <= Q(".001"), "electric norm")
    require(norm(z) <= Q(".01") and norm(J) <= Q(".15")
            and norm(L) <= Q("1.4") and norm(d*Z) <= Q(".01")
            and norm(d*chi) <= Q(".001") and norm(ct[1:])*4 <= Q(".001"),
            "analytic domain")
    # Cover omitted spatial terms, exponential remainder and parameter intervals.
    c, m = norm(C)+Q("1e-10"), norm(M)+Q("1e-10")
    k = Q("1e-8")
    a = (m+3*norm(d*chi)*k)/(1-norm(d*Z))
    image = (c+norm(L)*a+3*k*k/2)/2
    lip = (norm(L)*3*norm(d*chi)/(1-norm(d*Z))+3*k)/2
    require(max(image, a) < k and lip < 1, "constraint contraction")
    # For n>=5 the correction alone remains and n²/4^n is decreasing.
    slack = [k-image, k-a, 1-lip]
    for n in range(1, 6):
        slack.append(VOL-n*n*abs(L[n]))
        for i, bound in enumerate(B):
            slack.append(bound-n**3*abs(q[i, n]))
            correction = (a if i == 0 else k if i == 3 else 0)/Q(4**n)
            slack.append((BT if i == 7 else bound)-n*n*(abs(v[i, n])+correction))
    require(min(slack) > 0, "entry coefficients")
    return dict(hamiltonian=c, momentum=m, lapse_correction=a, sigma_correction=image,
                lipschitz=lip, slack=min(slack))


def delay_intervals(data, case):
    """Bounds for the limiting delay and the pole of the limiting rate profile."""
    wall, _, variation, _ = potentials(case, True)
    w, r = data["velocities"][1:3]
    D0 = -Q(w[0])-3*Q(r[0])
    L1 = Q(w[1])+3*Q(r[1])
    # In the volume equation w+3r, the two opposite half walls leave one wall.
    d = wall+4*EPS/DECAY
    b = variation+8*EPS/DECAY
    if D0 <= d or L1 <= b:
        raise ValueError("no positive limit enclosure")
    return dict(delay_min=2*(L1-b)/(RHO*(D0+d)**2),
                delay_max=2*(L1+b)/(RHO*(D0-d)**2),
                pole_min=RHO*(D0-d)/(L1+b),
                pole_max=RHO*(D0+d)/(L1-b))
