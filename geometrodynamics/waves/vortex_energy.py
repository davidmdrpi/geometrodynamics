"""Weighted cosine Galerkin evolution of the eight round vortex fields.

The two metric variables are s+3r and w+3r. All other components keep
the Packet convention. The auxiliary wave energy is positive even when
the physical quadratic energy is indefinite.
"""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh

from .vortex_packet import K, MU, Packet


def change(y, sign=1):
    out = y.copy()
    out[..., :2, :] += (3*sign)*y[..., 2:3, :]
    return out


def apply(matrix, y):
    return (matrix @ y[..., None])[..., 0]


def source(m, y, d, v):
    """After extraction of the eight divergence operators. Also used on balls."""
    Q, Z, r, c, z, f, phi, pi = y
    _, vol, rx, cx, zx, fx, px, bx = d
    _, rate, rt, ct, zt, ft, pt, bt = v
    s, w, wx, wt = Q-3*r, Z-3*r, vol-3*rx, rate-3*rt
    u, h, k, W, N2 = m.w, m.r, m.c, m.W, m.N**2
    B, U = m.B, N2/m.R**2
    e = np.expm1(2*s)
    lapse = N2*(1+e)
    b = W*(zx+2*u*z)
    mag = np.expm1(-2*w)*B**2 + np.exp(-2*w)*(b*(2*B+b)-(W*zt)**2)
    H = N2*m.h*np.expm1(2*s-6*r)
    lam = N2*m.L*e
    curv = U*np.expm1(2*s-2*r)
    trig = U*np.exp(2*s-2*r)*np.sin(c)
    angle = 2*m.chi
    grad = m.F*(curv*np.sin(m.chi)**2 + trig*np.sin(angle+c))
    dc = (k+cx)*vol-ct*rate-1.5*(curv*np.sin(angle)+2*trig*np.cos(angle+c))
    dz = 2*(m.wxx+3*u*h)*z+(3*rx-wx)*(B+b)/W-(3*rt-wt)*zt

    j, jx, jt = W*f, W*(fx+u*f), W*ft
    delta = np.expm1(2*(Q-Z))
    pot = N2*(e*m.U+(1+e)*(m.dU*j+m.remainder(j)))
    wind = m.wind*(delta*m.g**2+(1+delta)*j*(2*m.g+j))
    force = j*(m.ddU+4*m.alpha*j*(3*m.g+j))
    df = ((m.wxx+(u+3*h)*u-m.wind)*f + vol*(m.gx+jx)/W-rate*ft
          -m.wind*delta*(m.g/W+f)-N2*(e*m.dU+(1+e)*force)/W)

    inv = np.exp(-6*r)/m.R**6
    electric = pi-m.aH*phi
    scalar, flux = MU*lapse*phi**2, lapse*inv*electric**2
    vector = inv/m.m2*(bt**2-bx**2)
    dp = vol*px-rate*pt-lapse*(MU*phi-m.aH*inv*electric)
    db = (wx-3*rx)*bx-(wt-3*rt)*bt-m.m2*lapse*electric

    dw = (wx*vol-wt*rate+(lam-H+pot)/2+.75*mag+wind
          +K*(scalar/4-flux/2+.75*vector))
    dr = (rx*vol-rt*rate+(lam+H+pot)/2-mag/4+grad-2*curv
          +K*(scalar/4+flux/2-vector/4))
    ds = (lam-H+mag/2+m.F*(cx*(2*k+cx)-ct**2)+pot+jx*(2*m.gx+jx)-jt**2
          +K*(scalar/2-flux+vector/2+px**2-pt**2)
          -dw-3*dr+wx**2+3*rx**2-wt**2-3*rt**2)/2
    out = (ds+3*dr+12*h*rx, dw+3*dr, dr+h*vol, dc, dz, df, dp, db)
    if m.background_acc is not None:
        out = tuple(x+b for x, b in zip(out, change(m.background_acc), strict=True))
    if hasattr(m, "extra"):
        return tuple(x+e*y for x, e, y in zip(out, m.extra, d, strict=True))
    return out


class Coordinate:
    def __init__(self, p):
        ell = np.linspace(0, p["end"], 16385)
        x = cumulative_simpson(1/p["fields"](ell)["N"], x=ell, initial=0)
        self.speed = np.pi/(2*x[-1])
        self.ell = CubicSpline(x*self.speed, ell)
        self.theta = CubicSpline(ell, x*self.speed)

    def basis(self, theta, n):
        k = 2*np.arange(n)+np.array([[0], [1]])
        phase = theta[:, None]*k[:, None, :]
        omega = k[:, None, :]*self.speed
        T = np.cos(phase)
        return tuple(a[np.array(Packet.odd, int)] for a in
                     (T, -omega*np.sin(phase), -omega**2*T))


class Samples(Packet):
    """Background and optional independent midpoint constraint quadrature."""

    def __init__(self, p, coord, theta):
        self.p, self.n = p, len(theta)
        self.ell = coord.ell(theta)
        g = p["fields"](self.ell)
        # Same regular extension as Patch below the BVP cutoff.
        if not p.get("analytic_axis"):
            ratio = np.minimum(1., self.ell/(3.e-5*p["b"]))
            for key in ("W", "g", "dN", "dR", "dchi", "ddW", "dU"):
                g[key] = g[key]*ratio
        self.N, self.W, self.R = N, W, R = g["N"], g["W"], g["R"]
        self.a, self.w, self.r, self.c = g["dN"], N*g["dW"]/W, N*g["dR"]/R, N*g["dchi"]
        self.wxx = N**2*g["ddW"]/W+self.a*self.w
        self.F, self.chi = g["wound"], g["chi"]
        self.B, self.h, self.L = N*g["B"], g["H"]**2/2, g["Lambda"]
        self._matter(g)

    @classmethod
    def monitor(cls, solver):
        # Independent nodes, recover the retained span by discrete orthogonality.
        n, coord = solver.n, solver.coord
        m = 2*n
        theta = (np.arange(m)+.5)*np.pi/(2*m)
        grid = cls(solver.p, coord, theta)
        T, D, DD = coord.basis(theta, n)
        inverse = (2/m)*T.transpose(0, 2, 1)
        inverse[~np.array(Packet.odd), 0] *= .5
        grid.D, grid.D2 = D@inverse, DD@inverse
        grid.tip = inverse.sum(axis=1)
        # Integrate each block of eight midpoints by polynomial interpolation.
        count = min(8, m)
        while m % count:
            count -= 1
        nodes = (np.arange(count)+.5)*2/count-1
        powers = np.arange(count)
        block = np.linalg.solve(np.vander(nodes, increasing=True).T,
                                (1+(-1.)**powers)/(powers+1))
        weights = np.tile(block, m//count)*(count*np.pi/(4*m))
        grid.integral = weights*grid.W*grid.R**3/coord.speed
        return grid, T


class Galerkin:
    def __init__(self, p, n, damping=5., multiple=3, *, sine=False):
        if n < 2 or multiple < 2 or not np.isfinite(damping) or damping < 0:
            raise ValueError("invalid wave discretization")
        self.p, self.n = p, n
        self.coord = coord = Coordinate(p)
        nodes, weights = np.polynomial.legendre.leggauss(multiple*n)
        theta = (nodes+1)*np.pi/4
        self.grid = g = Samples(p, coord, theta)
        self.T, self.D, self.D2 = coord.basis(theta, n)
        T, D = self.T, self.D
        P = g.W*g.R**3
        h = np.array([np.ones_like(P), P**2, P, P, g.W**2*P, g.W**2*P, P, g.W/g.R**3])
        self.damping, self.sine = damping, sine
        if sine:
            powers = np.array([0, 2, 1, 1, 3, 3, 1, 1])[:, None]
            h = np.sin(theta)**powers
            u, r = g.w, g.r
            b = u+3*r
            drift = np.array([0*b, 2*b, b, b, 3*(u+r), 3*(u+r), b, u-3*r])
            g.extra = drift-powers*coord.speed/np.tan(theta)
        self.weights = H = h*(np.pi/4*weights/coord.speed)
        self.mass = M = T.transpose(0, 2, 1)@(H[:, :, None]*T)
        self.stiffness = A = D.transpose(0, 2, 1)@(H[:, :, None]*D)
        self.project = np.linalg.solve(M, T.transpose(0, 2, 1)*H[:, None, :])
        self.wave = -np.linalg.solve(M, A)
        blocks, factors = [], []
        for a, m in zip(A, M):
            values, vectors = eigh(a, m)
            rates = damping*(np.maximum(values, 0.)/values[-1])**12
            factors.append(np.sqrt(rates)[:, None]*(vectors.T@m))
            blocks.append((vectors*rates)@(vectors.T@m))
        self.drag = np.array(blocks)
        self.factor = np.array(factors)

    def force(self, y, v):
        return np.array(source(self.grid, apply(self.T, y), apply(self.D, y), apply(self.T, v)))

    def rhs(self, y, v):
        return apply(self.wave, y)-apply(self.drag, v)+apply(self.project, self.force(y, v))

    def norm(self, y, v):
        return np.sqrt(np.sum(y*apply(self.stiffness+self.mass, y)+v*apply(self.mass, v)))

    def axis(self, y):
        return np.sum(y[0]-y[1])

    def sample_modes(self, ell, state):
        T = self.coord.basis(self.coord.theta(ell), self.n)[0]
        return change(apply(T, state), -1)
