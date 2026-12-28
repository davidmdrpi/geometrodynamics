"""Coupled regular-axis series in z = (x/(3T))². See docs/vortex_regularity.md."""

from math import comb

import numpy as np
from scipy.integrate import solve_ivp

from geometrodynamics.waves.vortex_packet import K, MU, pull
from .vortex_characteristic import ELL, products, tensor_bounds


def profiles(p, spacing, y, v):
    """Convert proper-grid perturbations into regular, absolute conformal fields."""
    ell = (np.arange(y.shape[1])+.5)*spacing
    nodes, weights = np.polynomial.legendre.leggauss(24)
    mid = ell[:, None]/2
    sub = mid*(1+nodes)
    g = p["fields"](sub.ravel())
    x = mid[:, 0]*((1/g["N"]).reshape(sub.shape)@weights)
    # dA0/dell = B W0. Continue W0 to zero inside the static solver's cutoff.
    integrand = g["B"]*g["W"]
    if not p.get("analytic_axis"):
        integrand *= np.minimum(1., sub.ravel()/(3.e-5*p["b"]))
    potential = mid[:, 0]*(integrand.reshape(sub.shape)@weights)
    g = p["fields"](ell)
    ratio = g["W"]/x
    q = y.copy()
    u = v.copy()
    q[:4] += np.array([np.log(g["N"]), np.log(ratio), np.log(g["R"]), g["chi"]])
    q[4] = potential/x**2+ratio**2*y[4]
    q[5] = g["g"]/x+ratio*y[5]
    u[4] *= ratio**2
    u[5] *= ratio
    return x, q, u


def fit(profile, T, degree):
    """Fit only samples within 3T. Impose axis elementary flatness on the constant term."""
    x, q, u = profile
    keep = x <= 3*T
    if T <= 0 or degree < 2 or keep.sum() <= degree:
        raise ValueError("insufficient samples for axis fit")
    values = np.vstack([q, T*u])[:, keep]
    design = np.polynomial.polynomial.polyvander((x[keep]/(3*T))**2, degree)
    out = np.linalg.lstsq(design, (values-values[:, :1]).T, rcond=None)[0].T
    out[:, 0] += values[:, 0]
    state = out.reshape(2, 8, -1)
    mismatch = max(abs(state[:, 0, 0]-state[:, 1, 0]))
    state[:, 0, 0] = state[:, 1, 0]
    return state, float(mismatch), int(keep.sum())


def exponential(q):
    """Series coefficients of exp(q), via (exp q)' = q' exp q."""
    result = np.empty_like(q)
    result[0] = np.exp(q[0])
    derivative = np.arange(1, len(q))*q[1:]
    for i in range(1, len(q)):
        result[i] = np.dot(derivative[:i], result[i-1::-1])/i
    return result


def shift(q):
    """Multiply by z in the truncated series ring."""
    return np.concatenate(([0.], q[:-1]))


def drop(q):
    """(q-q(0))/z with zero next coefficient."""
    return np.concatenate((q[1:], [0.]))


class Disk:
    """Full round equations for log N, log(W/x), log R, chi, A/x², g/x, phi, Pi."""

    def __init__(self, p, initial, T):
        if (initial.shape[:2] != (2, 8) or initial.ndim != 3 or T <= 0
                or not np.isfinite(initial).all() or not np.isfinite(T)
                or (initial[:, 0, 0] != initial[:, 1, 0]).any()):
            raise ValueError("invalid regular axis")
        self.initial = initial
        self.p = p
        self.T0 = T
        self.b = p["b"]
        self.m2, self.hc = p["mass_vector"]**2, pull(p)
        self.vev2 = p["vev"]**2
        self.alpha = p["mass"]**2/(8*self.vev2)
        bg = p["fields"](np.zeros(1))
        self.F, self.lam, self.q2 = bg["wound"], bg["Lambda"], p["q2"]
        self.powers = 2*np.arange(initial.shape[-1])

    def clock(self, state):
        dw, dr = state[0, 1:3, 0]-self.initial[0, 1:3, 0]
        return self.T0*np.exp(dw+3*dr)

    def rhs(self, state, constraints=False, *, radius=3.):
        """Use z=(x/(radius*T))² for this evaluation. The default disk uses 3."""
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("invalid series radius")
        scale = radius**2
        q, v = state
        n = q.shape[-1]
        T = self.clock(state)
        tt = T*T
        one = np.zeros(n)
        one[0] = 1.

        def mul(a, b):
            return np.convolve(a, b)[:n]

        def square(a):
            return mul(a, a)

        # D = 2 d/dz, T² f_x h_x = z Df Dh / radius².
        def dot(a, b):
            return shift(mul(a, b))/scale

        D = np.zeros_like(q)
        D[:, :-1] = self.powers[1:]*q[:, 1:]
        second = (self.powers+1)*D/scale
        s, w, r, chi, A, G, phi, pi = q
        st, wt, rt, ct, At, Gt, pt, bt = v
        ds, dw, dr, dc, dA, dG, dp, db = D
        vol, time = dw+3*dr, wt+3*rt
        lapse = tt*exponential(2*s)
        inv = exponential(-6*r)
        # The vortex force divides by z. Compute the extra nonlinear
        # coefficient before dividing, even with zero next input mode.
        wind = exponential(np.append(2*(s-w), 0.))
        angle = exponential(2j*chi)
        curvature = tt*exponential(2*(s-r))
        sigma = self.F*mul(curvature, (one-angle.real)/2)
        H = 4*self.q2*mul(lapse, inv)  # H_0²/2 = 4 Q²/R⁶, before the Einstein factors
        mag = 2*A+shift(dA)
        gauge = tt*exponential(-2*w)
        magnetic = mul(gauge, square(mag))
        electric = scale*mul(gauge, shift(square(At)))
        gx = G+shift(dG)
        vortex = scale*tt*shift(square(G))-self.vev2*one
        vacuum = mul(lapse, self.lam*one+self.alpha*square(vortex))
        winding = tt*mul(wind[:-1], square(G))
        grad, kinetic = tt*square(gx), scale*tt*shift(square(Gt))
        mass = MU*mul(lapse, square(phi))
        imbalance = pi-self.hc*phi
        flux = mul(lapse, mul(inv, square(imbalance)))
        bx2, bt2 = dot(db, db), square(bt)

        if constraints:
            # T² Hamiltonian and T² momentum / sqrt(z).
            C = (-second[1]-3*second[2]-(2*dw+3*dr)/scale-dot(dw, dw)-6*dot(dr, dr)
                 -3*dot(dw, dr)+ds/scale+dot(ds, vol)+3*curvature+mul(st, time)
                 +3*mul(rt, rt+wt)-vacuum-(H+magnetic+electric+3*sigma
                 +self.F*(dot(dc, dc)+square(ct))+winding+grad+kinetic
                 +K*(mass+flux+dot(dp, dp)+square(pt)+mul(inv, bx2+bt2)/self.m2))/2)
            M = (-drop(self.powers*time)+mul(ds, time)+mul(st, vol)+drop(st-wt)
                 -mul(dw, wt)-3*mul(dr, rt)-self.F*mul(dc, ct)-scale*mul(gauge, mul(mag, At))
                 -scale*tt*mul(gx, Gt)-K*(mul(dp, pt)+mul(inv, mul(db, bt))/self.m2))/radius
            return np.array([C, M])

        field = magnetic-electric
        vector = mul(inv, bt2-bx2)/self.m2
        W = ((dw+vol)/scale+dot(dw, vol)-mul(wt, time)+(vacuum-H)/2
             +.75*field+winding+K*(mass/4-flux/2+.75*vector))
        R = (dr/scale+dot(dr, vol)-mul(rt, time)+(vacuum+H)/2-field/4
             +sigma-2*curvature+K*(mass/4+flux/2-vector/4))
        S = (vacuum-H+field/2+self.F*(dot(dc, dc)-square(ct))-W-3*R
             +2*dw/scale+dot(dw, dw)+3*dot(dr, dr)-square(wt)-3*square(rt)+grad-kinetic
             +K*(mass/2-flux+vector/2+dot(dp, dp)-square(pt)))/2
        C = dc/scale+dot(dc, vol)-mul(ct, time)-1.5*mul(curvature, angle.imag)
        Z = dA/(scale/3)+mul(3*dr-dw, mag)/scale+mul(wt-3*rt, At)
        U = (dG/(scale/3)+mul(vol, gx)/scale-mul(time, Gt)-mul(wind[1:], G)/scale
             -4*self.alpha*mul(lapse, mul(vortex, G)))
        P = dp/scale+dot(vol, dp)-mul(time, pt)-mul(lapse, MU*phi-self.hc*mul(inv, imbalance))
        B = db/scale+dot(dw-3*dr, db)-mul(wt-3*rt, bt)-self.m2*mul(lapse, imbalance)
        acc = second+np.array([S, W, R, C, Z, U, P, B])
        # Enforce s(0)=w(0) and monitor the independent Hamiltonian constraint.
        acc[0, 0] = acc[1, 0]
        contraction = time[0]
        return np.stack((v+contraction*self.powers*q, acc+contraction*(1+self.powers)*v))

    def integrate(self, radii, step):
        """Locate all inward crossings plus the one zero of the circle velocity."""
        shape = self.initial.shape

        def rhs(lam, state):
            return self.rhs(state.reshape(shape)).ravel()

        def event(radius):
            def cross(lam, state):
                return state.reshape(shape)[0, 2, 0]-np.log(self.b*radius)
            cross.direction = -1
            return cross

        def reversal(lam, state):
            return state.reshape(shape)[1, 1, 0]

        events = [event(r) for r in radii]
        events[-1].terminal = True
        result = solve_ivp(rhs, (0., 100.), self.initial.ravel(), method="DOP853",
                           events=[reversal]+events, max_step=step, first_step=step,
                           rtol=1.e-9, atol=1.e-50)
        if result.status != 1 or any(len(t) != 1 for t in result.t_events):
            raise ArithmeticError("missing or repeated crossing")
        return np.array([y[0].reshape(shape) for y in result.y_events]), result.nfev


def scaled_curvature(state, T):
    """T times (w_xx, r_xx, phi_xx), with the full regular logarithms."""
    return 2*state[0, [1, 2, 6], 1]/(9*T)


def delay(state, T):
    return -scaled_curvature(state, T)[1]/state[1, 2, 0]


def errors(disk, state):
    """Normalized constraint residual polynomials on 0 <= x/(3T) <= 0.1."""
    C, M = disk.rhs(state, True)
    u = np.linspace(0., .1, 33)
    evaluate = np.polynomial.polynomial.polyval
    v = evaluate(u*u, state[1, :3].T)
    scale = (disk.clock(state)/disk.b)**2+v[0]**2+v[1]**2+3*v[2]**2
    return np.max(abs(np.array([evaluate(u*u, C), u*evaluate(u*u, M)]))/scale, axis=1)


def acceleration(disk, state):
    """Coordinate accelerations times the square of the integration clock."""
    v = state[1]
    return disk.rhs(state)[1]-(1+disk.powers)*v*(v[1, 0]+3*v[2, 0])


def start_values(axis, state, scale, T):
    """Data for the conditional estimate at the nineteenth halving."""
    from .vortex_bounds import invariants

    q = state[0, :, 0]
    v = state[1, :, 0]*scale
    radius, lapse = np.exp(q[2]), np.exp(q[0])
    hc = 2*axis.Q*axis.c
    E = axis.alpha*(q[7]-hc*q[6])
    dE = axis.alpha*(v[7]-hc*v[6])
    P = (2*axis.Q*lapse*T/radius**3)**2
    B, I = invariants(v[1], v[2], E, dE, P, axis.c)
    return dict(B=B, A=np.sqrt(I), du=v[1], T=T, N=lapse, radius=radius, E=E, phi=q[6],
                Y=np.sqrt(K)*v[7]/(axis.m*radius**3))


def budgets(axis, state, clock, scale):
    """#437 and #438 diagnostics on the evolved polynomials with the b/16 clock."""
    T = clock*scale
    power = scale**(2*np.arange(state.shape[-1]))
    q, v = state*power
    v = v/clock
    s, w, r, _, A, G, phi, pi = q
    hc = 2*axis.Q*axis.c
    a = tensor_bounds(v[1]-3*v[2], 3)
    beta = tensor_bounds(w-3*r, 4)[1:]/T
    ds = tensor_bounds(s, 3)
    V = [axis.m**2*np.exp(2*(s[0]+sum(abs(s[1:]))))]
    for j in range(3):
        V.append(2*sum(comb(j, k)*ds[k+1]*V[j-k] for k in range(j+1)))
    C = max(a[1:]+beta[1:]+V[1:])
    drive = hc*max(products(V, tensor_bounds(phi, 3), 3))
    fields = tensor_bounds(pi, 4)
    rates = tensor_bounds(v[7], 3)
    terms = [3*np.sqrt(np.pi)*T**(1-j)*np.hypot(np.hypot(fields[j], rates[j]), fields[j+1]/T)
             for j in range(4)]
    energy = np.dot(terms, [1/ELL, 1., T, T*T])

    # Convert full regular logarithms to perturbations for the #437 spatial sum.
    N2 = axis.lapse**2
    H = 2*axis.Q**2*N2/axis.b**6
    vacuum = N2*axis.potential/2
    Rxx = (N2/axis.b**2*(2-axis.F*np.sin(axis.chi)**2)
           -vacuum-H+axis.magnetic**2/4)/2
    Wxx = -(vacuum-H+.75*axis.magnetic**2+N2*axis.winding**2)/3-Rxx
    w2, r2, phi2, pi2 = 2*q[[1, 2, 6, 7], 1]/(9*T)
    rest = (6*abs(w2-T*Wxx)+8*abs(r2-T*Rxx)+np.sqrt(K)*abs(phi2)
            +T*(7*np.exp(-2*w[0])*A[0]**2+2*G[0]**2))
    spatial = rest+axis.alpha/axis.c*abs(pi2)
    # Exploratory change of variable u=x²/T. Multiply coefficient n by
    # (1/(9T))^n. These are finite sums, not bounds on omitted orders.
    series = np.vstack((q[[0, 1, 2, 6]], T*(v[1]-3*v[2])))
    levels = np.max(abs(series[:, 1:]), axis=0)*(1/(9*T))**np.arange(1, len(s))
    return dict(T=T, energy=energy, C=C, drive=drive, TL=spatial, TL_rest=rest,
                levels=levels.tolist(), phi=phi[0],
                support=T*(7*np.exp(-2*w[0])*A[0]**2+2*G[0]**2),
                TH=2*np.sqrt(K)/axis.m*abs(pi2), pi_xx=pi2/T)
