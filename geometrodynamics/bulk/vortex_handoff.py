"""Analytic constraint correction for the b/2 fit. See docs/vortex_closed.md."""

from fractions import Fraction as Q

import numpy as np

from .vortex_bridge import POS, VEL
from .vortex_tail import K


def centre(T, q, v):
    """Freeze normalized polynomials in z=x²/(0.016 T) as exact decimal inputs."""
    q = q.copy()
    q[:3, 0] = np.exp(q[:3, 0])
    q[2, 0] = .05

    def rows(a):
        return [[format(x, ".14e") for x in row] for row in a*16.**np.arange(a.shape[1])]

    return dict(T=format(T, ".14e"), q=rows(q), v=rows(v))


def certify(data):
    """Rational norm test for the two omitted analytic velocity profiles."""
    def require(ok, label):
        if not ok:
            raise ValueError(label)

    def parse(rows):
        a = np.array([[Q(x) for x in row] for row in rows], object)
        require(a.shape in ((8, 5), (8, 7)), "wrong degree")
        return np.pad(a, ((0, 0), (0, 13-a.shape[1])), constant_values=Q(0))

    def mul(x, y):
        z = np.convolve(x, y)
        require(not any(z[13:]), "incomplete polynomial")
        return z[:13]

    def norm(x):
        return sum(abs(b)*6**i for i, b in enumerate(x))

    q, v = parse(data["q"]), parse(data["v"])
    T = Q(data["T"])
    N, W, R = q[:3, 0]
    require(N == W and Q(".0075") < N < Q(".009") and R == Q(".05")
            and Q(".00007") < T < Q(".00008"), "geometry")
    q[:3, 0] = Q(0)
    s, w, r, c, A, G, phi, pi = q
    st, wt, rt, ct, at, gt, pt, bt = v
    d = 2*np.arange(13)
    Z, L = w+3*r, wt+3*rt
    F = Q("2.976083726075489")
    require(st[0] == wt[0] and norm(L) < Q("2.8") and norm(d*Z) < Q(".08")
            and norm(d*c) < Q(".015") and norm(ct) < 1 and ct[0]-6*norm(ct[1:]) > Q(".7"),
            "velocity inverses")
    require(all(6*norm(a[1:]) < Q(".01") and norm(d*a) < Q(".02") for a in q)
            and norm(A) < Q(".007") and norm(d*A) < Q(".0001")
            and norm(G) < Q(".04") and norm(phi) < Q(".05") and abs(pi[0]) < Q(".29")
            and norm(at) < Q(".0001") and norm(gt) < Q(".011") and norm(bt) < Q(".00006"),
            "small terms")
    spatial = (-d*d*Z-d*w-mul(d*w, d*w)-6*mul(d*r, d*r)-3*mul(d*w, d*r)
               +d*s+mul(d*s, d*Z)-(F*mul(d*c, d*c)+K*mul(d*phi, d*phi))/2)
    C = (mul(st, L)+3*mul(rt, rt+wt)-(F*mul(ct, ct)+K*mul(pt, pt))/2
         +T/Q(".016")*np.r_[spatial[1:], Q(0)])
    M = (st-wt-d*L+mul(d*s, L)+mul(d*Z, st)-mul(d*w, wt)
         -3*mul(d*r, rt)-F*mul(d*c, ct)-K*mul(d*phi, pt))
    err = Q("1e-6")
    ball = Q("5e-5")
    a = (norm(M)+err+3*norm(d*c)*ball)/(1-norm(d*Z))
    image = (norm(C)+err+norm(L)*a+3*ball**2/2)/2
    lip = (3*norm(L)*norm(d*c)/(1-norm(d*Z))+3*ball)/2
    require(max(a, image) < ball and lip < 1, "contraction")
    # Beyond degree six only h_s and k remain. n²/6^n decreases.
    for n in range(1, 8):
        for i in range(8):
            extra = (a if i == 0 else ball if i == 3 else Q(0))/6**n
            require(n**3*abs(q[i, n]) < POS[i] and n*n*(abs(v[i, n])+extra) < VEL[i],
                    "initial coefficient bound")
    return dict(lapse=a, sigma=image, lip=lip, C=norm(C)+err, M=norm(M)+err)


def project(data, model):
    """Evaluate the analytic constraint map through the retained degree."""
    T = float(data["T"])
    state = np.array([data["q"], data["v"]], float)
    q, v = state
    q[:3, 0] = np.log(q[:3, 0])
    q[7, 1:] *= T
    v[7] *= T
    # Disk uses its own initial state for its clock. Evaluate here on a fresh disk.
    from .vortex_regularity import Disk
    disk = Disk(model.p, state.copy(), T)
    radius = np.sqrt(.016/T)
    C, M = disk.rhs(state, constraints=True, radius=radius)
    M = radius*np.r_[0., M[:-1]]
    d = 2*np.arange(len(C))

    def mul(x, y):
        return np.convolve(x, y)[:len(C)]

    def solve(b, a):
        x = np.zeros_like(a)
        for i in range(len(x)):
            x[i] = (b[i]-mul(a, x)[i])/a[0]
        return x

    k = np.zeros_like(C)
    for _ in range(8):
        h = solve(-M+disk.F*mul(d*q[3], k), (d == 0)+d*(q[1]+3*q[2]))
        k = solve(C+mul(v[1]+3*v[2], h)-disk.F*mul(k, k)/2, disk.F*v[3])
    v[0] += h
    v[3] += k
    return state/16.**np.arange(len(C)), T
