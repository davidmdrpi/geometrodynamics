"""Local radial continuation of an incoming round vortex solution."""

import numpy as np

from geometrodynamics.bulk.neck_opening import geometry
from geometrodynamics.waves.vortex_packet import K as GRAVITY, Packet


def stencil(n, offset, width=5):
    """Interpolate even cell-centred data and its first two grid derivatives.

    The axis is a reflection plane. For the outer buffer we freeze the last
    cells, so that the outermost rows of these matrices are unused.
    """
    nodes = np.arange(-width, width+1)
    vand = np.vander(nodes/width, len(nodes), increasing=True).T
    weights = []
    for k in (0, 1, 2):
        powers = np.arange(k, len(nodes))
        rhs = np.zeros(len(nodes))
        rhs[k:] = (offset/width)**(powers-k)/width**k
        for j in range(k):
            rhs[k:] *= powers-j
        coeff = np.linalg.solve(vand, rhs)
        a = np.zeros((n, n))
        for i in range(n-width):
            idx = i+nodes
            np.add.at(a[i], np.where(idx < 0, -idx-1, idx), coeff)
        weights.append(a)
    return weights


def edge_derivatives(n):
    """Independent check at integer grid points, with no sample at zero."""
    _, dx, dxx = stencil(n, 0.)
    for i in range(5):
        # Nearest eleven non-zero integer nodes. Reflect through zero.
        nodes = np.arange(i-4, i+7)
        nodes = nodes[nodes != 0]
        if len(nodes) < 11:
            nodes = np.append(nodes, i+7)
        vand = np.vander((nodes-i-1)/6., 11, increasing=True).T
        for k, a in enumerate((dx, dxx), 1):
            rhs = np.zeros(11)
            rhs[k] = k/6.**k
            a[i] = 0
            np.add.at(a[i], abs(nodes)-1, np.linalg.solve(vand, rhs))
    return dx, dxx


class Patch(Packet):
    """Uniform static proper-distance grid. Only the local equations are inherited."""

    def __init__(self, p, spacing, edge, level=0, check=False):
        b = p["b"]
        self.p, self.spacing = p, spacing
        offset = .5 if check else 0.
        self.level = level
        b /= 2**level
        edge /= 2**level
        self.n = n = round((edge+.24*b)/spacing)
        if n % 2 or edge < .25*b or self.n*spacing-edge < .16*b+5*spacing:
            raise ValueError("patch exceeds background or buffer resolution")
        self.ell = (np.arange(n)+.5+offset)*spacing
        g = p["fields"](self.ell)
        # The static BVP clamps at ell = 3e-5 b. Continue using regular parity.
        if not p.get("analytic_axis"):
            ratio = np.minimum(1., self.ell/(3e-5*p["b"]))
            for key in ("W", "g", "dN", "dR", "dchi", "ddW", "dU"):
                g[key] = g[key]*ratio
        self.N, self.W, self.R = N, W, R = g["N"], g["W"], g["R"]
        self.a, self.w, self.r, self.c = g["dN"], N*g["dW"]/W, N*g["dR"]/R, N*g["dchi"]
        self.wxx = N**2*g["ddW"]/W + self.a*self.w
        self.F, self.chi = g["wound"], g["chi"]
        self.B, self.h, self.L = N*g["B"], g["H"]**2/2, g["Lambda"]
        self._matter(g)
        self.I, _, _ = stencil(n, offset)
        if check:
            dx, dxx = edge_derivatives(n)
        else:
            _, dx, dxx = stencil(n, 0.)
        self.D = np.broadcast_to((N/spacing)[:, None]*dx, (8, n, n))
        self.D2 = np.broadcast_to((N/spacing)[:, None]**2*dxx+self.a[:, None]*self.D[0],
                                  (8, n, n))
        self.tip = np.broadcast_to(stencil(n, -.5)[0][0], (8, n))
        self.inner = self.ell <= .1*b
        f = np.clip((self.ell-edge)/(.16*b), 0., 1.)
        self.taper = 1-f**4*(35-84*f+70*f**2-20*f**3)
        self.horizon = (edge-.1*b)/max(N)

    def transfer(self, parent, y, v):
        if hasattr(parent, "sample_modes"):
            return parent.sample_modes(self.ell, np.stack([y, v]))
        u = 2*(np.arcsinh(self.ell/self.p["b"])/np.arcsinh(self.p["end"]/self.p["b"]))**2-1
        T = np.polynomial.chebyshev.chebvander(u, parent.n)
        interp = [T@row[-1] for row in parent.rows]
        return tuple(np.array([interp[int(o)]@a for o, a in zip(parent.odd, q)]) for q in (y, v))

    def refine(self, y, v):
        """Subdivide cells on the central half of the patch by even interpolation."""
        left = stencil(self.n, -.25)[0][:self.n//2]
        right = stencil(self.n, .25)[0][:self.n//2]
        matrix = np.stack((left, right), axis=1).reshape(self.n, self.n)
        return y@matrix.T, v@matrix.T

    def scale(self, v):
        return self.p["b"]**-2+v[0]**2+v[1]**2+3*v[2]**2

    def clock(self, y, v):
        tip = self.tip[0]
        return 1/np.sqrt(self.scale(v[:3]@tip)), self.p["lapse"]*np.exp(tip@y[0])

    def step(self, y, v, ds):
        """RK4 in dσ = √D_tip dt, evolving coordinate time and axis proper time too."""
        def stage(q, w):
            dt, lapse = self.clock(q, w)
            weight = dt*self.taper
            return np.stack((weight*w, weight*self.rhs(q, w))), np.array([dt, dt*lapse])

        state = np.stack((y, v))
        k1, a = stage(y, v)
        k2, b = stage(*(state+.5*ds*k1))
        k3, c = stage(*(state+.5*ds*k2))
        k4, d = stage(*(state+ds*k3))
        return state+ds/6*(k1+2*k2+2*k3+k4), ds/6*(a+2*b+2*c+d)

    def errors(self, y, v):
        defects = np.abs(self.rhs(y, v, True))[:, self.inner]
        return np.r_[np.max(defects/self.scale(v)[self.inner], axis=1),
                     np.max(defects, axis=1)*self.p["b"]**2]

    def read(self, y, v):
        tip = self.tip[0]
        b = self.p["b"]
        dt, lapse = self.clock(y, v)
        radius = np.exp(tip@y[2])
        rt = tip@v[2]
        rate = b*radius*rt/lapse
        g = geometry(self, y, v)
        K = b**4*(tip@g["K"])
        exponent = -1+(tip@v[0])/rt-(tip@self.rhs(y, v)[2])/rt**2
        # Velocity-dominated prediction using the two unsuppressed scalar momenta.
        chi = self.F*((tip@v[3])/rt)**2
        scalar = GRAVITY*((tip@v[6])/rt)**2
        slope = (tip@v[0])/rt
        prediction = 2*np.sqrt(6+(chi+scalar)/2)-4
        flux = lapse**2*(tip@self.h)*radius**-6/rt**2
        return [radius, rate, lapse, K, exponent, b*b*(tip@g["ricci"]),
                12*((1+rate**2)/radius**2)**2/K, self.axis(y), self.axis(v)*dt,
                slope, chi, scalar, prediction, flux]

    def imbalance(self, y, v):
        tip = self.tip[0]
        weight = np.sqrt(GRAVITY)/(2*np.sqrt(self.p["q2"]))
        E = weight*(tip@(y[7]-self.aH*y[6]))
        rt = tip@v[2]
        return [E, weight*self.aH*(tip@v[6])/rt, -weight*(tip@v[7])/rt,
                tip@y[1], rt, (tip@v[1])/rt]


def reduced_crossings(reference, targets, coupling):
    """Axis reduction normalized to r' = -1 at the supplied incoming radius."""
    from scipy.integrate import solve_ivp

    def force(_, state):
        u, du, dr, E, dE, logR = state
        wall = reference["magnetic"]*np.exp(4*u)
        push = wall*(1+E*E)/2
        return du, -push, push, dE, -coupling**2*wall*E, dr

    def reversal(_, state):
        return state[1]

    def crossing(target):
        def hit(_, state):
            return state[-1]-np.log(target)
        return hit

    events = [reversal]+[crossing(t) for t in targets]
    events[-1].terminal = True
    start = [0., -reference["a"], -1., reference["E"], reference["Eprime"],
             np.log(reference["radius"])]
    sol = solve_ivp(force, (0., 200.), start, method="DOP853", events=events,
                    rtol=1e-11, atol=1e-13, max_step=.25)
    if not sol.success or any(len(hits) != 1 for hits in sol.y_events):
        raise ArithmeticError("incomplete reduced solution")
    return dict(reversal=np.exp(sol.y_events[0][0, -1]),
                crossings=[dict(radius=t, a=u[0, 1]/u[0, 2], ratio=-u[0, 2], E=u[0, 3])
                           for t, u in zip(targets, sol.y_events[1:])])


def inward_margin(reference, coupling):
    """Uniform lower bound on -r' in the frozen-Pi reduction only."""
    energy = (reference["a"]**2+reference["magnetic"]*(1+reference["E"]**2)/4
              + reference["Eprime"]**2/(4*coupling**2))
    return 1+reference["a"]-np.sqrt(energy)
