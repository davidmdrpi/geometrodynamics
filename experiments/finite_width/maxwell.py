"""Finite pulses of an axial Maxwell multipole on the induced section."""
from dataclasses import dataclass
from math import comb

import numpy as np
from numpy.polynomial.legendre import Legendre
from scipy.interpolate import CubicHermiteSpline
from scipy.special import roots_jacobi
from scipy.sparse import coo_matrix


@dataclass(frozen=True)
class Pulse:
    ell: int
    duration: float = .4
    load: float = 1.

    def __post_init__(self):
        if (self.ell < 0 or int(self.ell) != self.ell or self.duration <= 0
                or self.load <= 0 or not np.isfinite([self.duration, self.load]).all()):
            raise ValueError("invalid pulse")

    @property
    def barrier(self):
        return self.ell*(self.ell+1)

    def incoming(self, time, scale):
        # Integral of sin^8 over one half-period, divided by the interval.
        power = self.load*self.duration*comb(8, 4)/256
        u = time/self.duration
        shape = np.where((u > 0) & (u < 1), np.sin(np.pi*u)**4, 0.)
        phase = scale*np.sqrt(self.barrier)*time
        return np.stack([shape*np.cos(phase), -shape*np.sin(phase)], axis=-1)/np.sqrt(power)


def mesh(cells, edge=.30, degree=8):
    """Lumped mass and symmetric weak stiffness on shared Lobatto endpoints."""
    p = Legendre.basis(degree)
    z = np.r_[-1., roots_jacobi(degree-1, 1., 1.)[0], 1.]
    m = degree+1
    width = edge/cells
    w = width*2/(degree*m*p(z)**2)
    diff = z[:, None]-z
    d = (p(z)[:, None]/p(z))/(diff+np.eye(m))
    np.fill_diagonal(d, 0.)
    d -= np.diag(d.sum(axis=1))
    k = d.T@(w[:, None]*d)/width**2
    ix = degree*np.arange(cells)[:, None]+np.arange(m)
    x = (width*(2*np.arange(cells)[:, None]+1+z)-edge)
    mass = np.bincount(ix.ravel(), np.tile(w, cells))
    i, j = np.broadcast_arrays(ix[:, :, None], ix[:, None, :])
    stiff = coo_matrix((np.tile(k.ravel(), cells), (i.ravel(), j.ravel()))).tocsr()
    return np.r_[x[:, :-1].ravel(), edge], mass, stiff


def optical_series(log_f, steps):
    """Stream F² and its time derivative on half steps, using Hermite data."""
    for i in range(0, len(log_f)-1, 16):
        block = log_f[i:i+17]
        times = np.arange(len(block))*.001
        poly = CubicHermiteSpline(times, block[:, 0], block[:, 1])
        t = np.arange((len(block)-1)*2*steps+1)*(.0005/steps)
        f = np.exp(2*poly(t))
        df = 2*f*poly(t, 1)
        for j in range(0, len(t)-1, 2):
            yield f[j:j+3], df[j:j+3]


def solve(grid, log_f, pulses, scale, steps):
    """RK4 of the open wave equation and the four accumulated energy terms.

    Time samples of log_f have spacing 0.001 and columns log(F), d_t log(F).
    Each pair of adjacent real columns evolves the two incident quadratures.
    """
    x, mass, stiffness = grid
    if (log_f.shape[1:] != (2, len(x)) or len(log_f) < 2 or not pulses or steps < 1
            or not np.isfinite(log_f).all() or not np.isfinite(scale)):
        raise ValueError("invalid evolution")
    dt = .001/steps
    count = (len(log_f)-1)*steps
    t = .5*dt*np.arange(2*count+1)
    drive = np.concatenate([p.incoming(t, scale) for p in pulses], axis=1)
    barrier = np.repeat([float(p.barrier) for p in pulses], 2)
    load = np.repeat([p.load for p in pulses], 2)
    inv = 1/mass[:, None]
    u = np.zeros((len(x), len(load)))
    v = np.zeros_like(u)
    ledger = np.zeros((4, len(load)))
    peak = np.zeros(len(pulses))

    def rhs(u, v, f, df, a):
        accel = -(stiffness@u)*inv-(f[:, None]*u)*barrier
        accel[0] -= load*v[0]/mass[0]
        accel[-1] += load*(2*a-v[-1])/mass[-1]
        work = .5*barrier*np.einsum("i,ij,ij->j", mass*df, u, u)
        rates = np.array([load*a*a, load*v[0]**2, load*(v[-1]-a)**2, work])
        return accel, rates

    def pair(values):
        return values[..., ::2]+values[..., 1::2]

    for j, (f, df) in enumerate(optical_series(log_f, steps)):
        a1, l1 = rhs(u, v, f[0], df[0], drive[2*j])
        v2 = v+dt/2*a1
        a2, l2 = rhs(u+dt/2*v, v2, f[1], df[1], drive[2*j+1])
        v3 = v+dt/2*a2
        a3, l3 = rhs(u+dt/2*v2, v3, f[1], df[1], drive[2*j+1])
        v4 = v+dt*a3
        a4, l4 = rhs(u+dt*v3, v4, f[2], df[2], drive[2*j+2])
        u += dt/6*(v+2*(v2+v3)+v4)
        v += dt/6*(a1+2*(a2+a3)+a4)
        ledger += dt/6*(l1+2*(l2+l3)+l4)

        # Sample the independent state energy at each background output.
        if (j+1) % steps == 0:
            # A free pulse can leave a constant offset. Remove the exact
            # stiffness null mode before forming the nearly zero gradient energy.
            grad = u-u[:1] if not barrier.any() else u
            twice = (np.einsum("i,ij,ij->j", mass, v, v)
                     +np.einsum("ij,ij->j", grad, stiffness@grad)
                     +barrier*np.einsum("i,ij,ij->j", mass*f[2], u, u))
            left = .5*pair(twice)
            incident, through, reflected, work = pair(ledger)
            peak = np.maximum(peak, abs(left+through+reflected-incident-work))
    out = np.array([incident, through, reflected, left, work, peak]).T
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite wave")
    return [dict(ell=p.ell, duration=p.duration, load=float(p.load),
                 incoming=float(i), T=float(t), R=float(r), E=float(e), W=float(w),
                 peak=float(b), S=float(t/(t+r)) if t+r > 0 else None)
            for p, (i, t, r, e, w, b) in zip(pulses, out)]
