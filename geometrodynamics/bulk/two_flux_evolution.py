"""Nonlinear radial Einstein, Maxwell and sigma equations in conformal coordinates."""

from __future__ import annotations

import numpy as np
from scipy.linalg import eig, lu_factor, lu_solve
from numpy.polynomial import chebyshev as cheb

from . import two_flux_space as tf

RESONANCE = 0.5454907412548661
DETUNED = 0.54550
G = 131.70656


def tail(t, base, first=0, second=0):
    return (np.expm1(t)-t)*base+np.expm1(t)*first+np.exp(t)*second


class Radial:
    """Round even sector on the tip-to-equator interval. Evolve deviations from equilibrium.

    Each state has shape (5, n). The logarithms of the conformal scale and the two radii
    have Neumann data at the equator. The sigma angle and Maxwell deviations vanish there.
    """

    odd = (False, False, False, True, True)
    steady = True                                   # refuse a space that grows by itself

    def __init__(self, space, n):
        self.p, self.n = space, n
        b = space["b"]
        top = np.arcsinh(space["end"]/b)
        # Radau nodes in y² including the equator, omitting the polar coordinate singularity.
        u = -np.cos(np.pi*(np.arange(n+1)+0.5)/(n+0.5))
        y = top*np.sqrt((u+1)/2)
        ell = b*np.sinh(y)
        bg = tf.fields(space, ell)
        self.ell = ell[:-1]
        T, dT, ddT = [cheb.chebval(u, cheb.chebder(np.eye(n+1), k, axis=0)).T for k in range(3)]
        # d/dx = N d/dell. Eliminate the equatorial condition from the basis.
        dy = bg["N"]/(b*np.cosh(y))
        du = 4*y*dy/top**2
        ddu = 4*dy**2/top**2 + du*(bg["dN"]-np.tanh(y)*dy)
        P = dT*du[:, None]
        PP = ddT*du[:, None]**2 + dT*ddu[:, None]
        rows = []
        for bc in (P[-1], T[-1]):
            inv = np.linalg.inv(np.vstack([T[:-1], bc]))[:, :-1]
            rows.append((P[:-1]@inv, PP[:-1]@inv, (-1.)**np.arange(n+1)@inv,
                         T[-1]@inv, inv))
        self.rows = rows
        self.D, self.D2, self.tip, self.eq = [np.stack([rows[int(odd)][k] for odd in self.odd])
                                              for k in range(4)]
        g = tf.fields(space, self.ell)
        self.N, self.W, self.R = N, W, R = g["N"], g["W"], g["R"]
        self.a, self.w, self.r, self.c = g["dN"], N*g["dW"]/W, N*g["dR"]/R, N*g["dchi"]
        self.wxx = N**2*g["ddW"]/W + self.a*self.w
        self.F, self.chi = g["wound"], g["chi"]
        self.B = N*g["B"]
        self.h = g["H"]**2/2
        self.L = g["Lambda"]
        moments = 2/(1-4*np.arange((n+1)//2)**2)
        self.integral = (np.linalg.inv(T[:-1,:-1])[::2].T@moments
                         * b*np.cosh(y[:-1])*top**2/(4*y[:-1])*W*R**3/N)
        self.nodes = u[:-1]
        self._matter(g)
        self.matrix = self.jacobian(lambda z: self.rhs(z, np.zeros_like(z)))
        values, left, right = eig(self.matrix, left=True)
        ix = np.argsort(abs(values))[:2]
        real = np.max(abs(values[ix].imag)) < 1e-10
        if not real or (self.steady and np.any(values[ix].real >= 0)):
            raise ValueError("unresolved or unstable slow pair")
        self.values = values
        self.freq = np.sqrt(np.abs(values[ix].real))
        modes = right[:, ix].real.T.reshape(2, -1, n)
        self.modes = modes / (modes[:, 1]@self.eq[1])[:, None, None]
        proj = left[:, ix].real.T
        # Left eigenvectors are diagnostics only. Never truncate the evolving state.
        self.project = np.linalg.solve(proj@self.modes.reshape(2,-1).T, proj)

    def _matter(self, g):
        """Initialize any additional matter before linearization."""

    def jacobian(self, func):
        n, size = self.n, len(self.odd)
        return np.array([func(y).imag.ravel() for y in (1e-30j*np.eye(size*n)).reshape(-1, size, n)]).T/1e-30

    def derivatives(self, y):
        if y.ndim == 3:                             # several states side by side
            return self.D[:len(y)]@y, self.D2[:len(y)]@y
        return (self.D[:len(y)]@y[:, :, None])[:, :, 0], (self.D2[:len(y)]@y[:, :, None])[:, :, 0]

    def rhs(self, y, v, constraints=False):
        """Log perturbations of radial scale, W, R, then delta chi and delta A_theta/W0²."""
        s, w, r, c, z = y
        st, wt, rt, ct, zt = v
        der, sec = self.derivatives(y)
        sx, wx, rx, cx, zx = der
        wxx, rxx = sec[1:3]
        N2, B, F = self.N**2, self.B, self.F
        a, u, h, k = self.a, self.w, self.r, self.c
        b = self.W*(zx+2*u*z)
        e = self.W*zt
        # Differences from the static solution, without subtracting two large source terms.
        mag = np.expm1(-2*w)*B**2 + np.exp(-2*w)*(2*B*b+b*b)
        el = np.exp(-2*w)*e**2
        H = N2*self.h*np.expm1(2*s-6*r)
        lam = N2*self.L*np.expm1(2*s)
        U = N2/self.R**2
        curv = U*np.expm1(2*s-2*r)
        angle = 2*self.chi
        grad = F*(curv*np.sin(self.chi)**2 + U*np.exp(2*s-2*r)*np.sin(angle+c)*np.sin(c))
        vol = wx+3*rx
        time = wt+3*rt
        back = u+3*h
        if constraints:
            vx = self.derivatives(v)[0]
            energy = (-wxx-3*rxx - wx*(2*u+wx) - 6*rx*(2*h+rx) - 3*(u*rx+wx*(h+rx))
                      + a*vol + sx*(back+vol) + 3*curv + st*time + 3*rt*(rt+wt)
                      - lam - (H+mag+el+3*grad+F*(cx*(2*k+cx)+ct**2))/2)
            momentum = (-vx[1]-3*vx[2]+(a+sx)*time+st*(back+vol)-(u+wx)*wt-3*(h+rx)*rt
                        - F*(k+cx)*ct - np.exp(-2*w)*(B+b)*e)
            return energy, momentum
        dw = wx*back + (u+wx)*vol - wt*time + (lam-H)/2 + 0.75*(mag-el)
        dr = rx*back + (h+rx)*vol - rt*time + (lam+H)/2 - (mag-el)/4 + grad-2*curv
        ds = (lam-H+(mag-el)/2 + F*(cx*(2*k+cx)-ct**2) - dw-3*dr
              + wx*(2*u+wx)+3*rx*(2*h+rx)-wt**2-3*rt**2)/2
        dc = (cx*back+(k+cx)*vol-ct*time
              - 1.5*(curv*np.sin(angle)+2*U*np.exp(2*s-2*r)*np.cos(angle+c)*np.sin(c)))
        dz = (3*(u+h)*zx+2*(self.wxx+3*u*h)*z+(3*rx-wx)*(B+b)/self.W-(3*rt-wt)*zt)
        return sec + np.array([ds, dw, dr, dc, dz])

    def residual(self, y, v):
        C, M = self.rhs(y, v, True)
        return np.array([max(abs(C)), max(abs(M))])*self.p["b"]**2

    def axis(self, y):
        return self.tip[0]@(y[0]-y[1])

    def energies(self, y, v):
        """Kinetic and potential parts of twice the integrated constraint with static lapse.

        Integrate spatial curvature by parts. Remove the identically zero first variation
        analytically, including the regular-axis boundary term. Keep all higher orders.
        """
        s, w, r, c, z = y
        st, wt, rt, ct, zt = v
        _, wx, rx, cx, zx = self.derivatives(y)[0]
        a, u, h, k, F = self.a, self.w, self.r, self.c, self.F
        j = w+3*r-s
        l = j+2*s
        b = self.W*(zx+2*u*z)
        kinetic = (-2*st*(wt+3*rt)-6*rt*(wt+rt)+F*ct**2+np.exp(-2*w)*(self.W*zt)**2)

        grad = tail(j, 6*h*(u+h)+2*a*(u+3*h)-F*k*k,
                    6*(h*wx+(u+2*h)*rx)+2*a*(wx+3*rx)-2*F*k*cx, 6*rx*(wx+rx)-F*cx**2)
        mag = tail(j-2*w, self.B**2, 2*self.B*b, b*b)
        sn = np.sin(2*self.chi)
        delta = np.cos(2*self.chi)*np.sin(c)**2+sn*(np.sin(2*c)/2-c)
        sphere = tail(l-2*r, 6-3*F*np.sin(self.chi)**2, -3*F*sn*c, -3*F*delta)
        sources = self.N**2*(tail(l, 2*self.L)+tail(l-6*r, self.h)-sphere/self.R**2)
        tip = 2*self.p["lapse"]*self.p["b"]**3*tail(3*(self.tip[2]@r),1)
        return np.array([self.integral@(np.exp(j)*kinetic), self.integral@(sources+mag-grad)-tip])

    def energy(self, y, v):
        return self.energies(y,v).sum()

    def initial(self, A, sign=1):
        """Correct the spatial conformal factor and trace velocity, tuning one global amplitude."""
        if sign not in (-1, 1) or A <= 0:
            raise ValueError("expected positive amplitude and a phase sign")
        y = 2*A*self.modes[0]
        v = -2*A*self.freq[0]*self.modes[1]
        # Local metric regularity at the tip.
        y[0] -= self.axis(y)
        v[0] -= self.axis(v)
        # Add phi to all log radii. The Hamiltonian has a static lapse cokernel.
        # Border by a constant residual and pin the equatorial scale of the correction.
        eye = np.eye(self.n)
        zero = np.zeros_like(y)
        basis = np.zeros((self.n,*y.shape),complex)
        basis[:,:3] = 1e-25j*eye[:,None,:]
        h = np.array([self.rhs(z,zero,True)[0].imag for z in basis]).T/1e-25
        p = np.array([self.rhs(zero,z,True)[1].imag for z in basis]).T/1e-25
        h_inv = lu_factor(np.block([[h,np.ones((self.n,1))],[self.eq[0,None,:],np.zeros((1,1))]]))
        # The momentum residual is odd through the equator. Pin the homogeneous velocity there.
        p_inv = lu_factor(np.vstack([p[:-1],self.eq[0]]))
        for _ in range(7):
            C, M = self.rhs(y,v,True)
            y[:3] -= lu_solve(h_inv,np.r_[C,0])[:-1]
            v[:3] -= lu_solve(p_inv,np.r_[M[:-1],0])
            kinetic, potential = self.energies(y,v)
            if not (potential < 0 < kinetic):
                raise ValueError("signed energy pair cannot balance")
            v *= np.sqrt(-potential/kinetic)
        return y,sign*v

    def amplitudes(self, y, v):
        return (self.project@y.ravel()-1j*(self.project@v.ravel())/self.freq)/2


class Step:
    """Two-stage Radau IIA with a fixed linearized solve for the accelerations.

    For stage accelerations K, stage fields are y + c v + H² K and rates v + H K.
    Use the static linearization as a simplified Newton matrix, keeping the complete
    nonlinear force in the residual. The last stage is the step solution.
    """
    def __init__(self, m, dt, *, iterations=7, atol=1e-18):
        self.iterations, self.atol = iterations, atol
        self.m = m
        self.H = dt*np.array([[5.,-1.],[9.,3.]])/12
        self.c = self.H.sum(axis=1)
        self.HH = self.H@self.H
        self.max_delta = 0.
        self.factor = lu_factor(np.eye(2*m.matrix.shape[0])-np.kron(self.HH,m.matrix))

    def advance(self, y, v):
        shape = (2,)+v.shape
        p = y + self.c[:,None,None]*v
        Y, V = p, np.broadcast_to(v,shape)
        k = np.zeros((2,v.size))
        for _ in range(self.iterations):
            residual = np.array([self.m.rhs(q, u) for q,u in zip(Y,V)]).reshape(k.shape)-k
            delta = lu_solve(self.factor,residual.ravel()).reshape(k.shape)
            k += delta
            Y = p + (self.HH@k).reshape(shape)
            V = v + (self.H@k).reshape(shape)
            if np.max(abs(delta)) < self.atol:
                break
        correction = np.max(abs(delta))
        if not correction < max(1e-12, self.atol):
            raise RuntimeError(f"implicit step failed, final acceleration correction {correction}")
        self.max_delta = max(self.max_delta, float(correction))
        return Y[-1], V[-1]


def evolve(model, A, sign, max_dt, end=None, samples=80):
    """Free evolution after the single constraint solve. Record checks on a denser radial grid."""
    if max_dt <= 0 or samples < 1 or (end is not None and end <= 0):
        raise ValueError("positive time and sample count required")
    m = model
    check = type(m)(m.p, m.n+14)
    table = cheb.chebvander(check.nodes, m.n)
    interp = np.stack([table@m.rows[int(odd)][-1] for odd in m.odd])
    y,v = m.initial(A,sign)
    if end is None:
        end = 1/(2*G*A)
    count = int(np.ceil(end/max_dt))
    step = Step(m, end/count)
    scale = m.energies(y,v)[0]
    initial = abs(m.amplitudes(y,v))
    shape0 = m.energy(y*0, -m.freq[0]*2*A*m.modes[0])
    shape1 = m.energy(y*0, -m.freq[1]*2*A*m.modes[1])
    metrics = []
    trace = []
    off = np.r_[m.residual(y,v), m.axis(y), m.axis(v)]
    for j in range(count+1):
        if j == 0 or (j*samples)//count != ((j-1)*samples)//count:
            amp = m.amplitudes(y,v)
            gains = abs(amp)/initial
            field = (interp@y[...,None])[...,0]
            velocity = (interp@v[...,None])[...,0]
            C,M = check.residual(field,velocity)
            E2 = (abs(amp[0]/A)**2*shape0+abs(amp[1]/A)**2*shape1)/scale
            E = check.energy(field,velocity)/scale
            flux = check.integral@((check.derivatives(field)[0][4]+2*check.w*field[4])*check.W/check.R**3)
            metrics.append([C,M,abs(m.axis(y)),abs(m.axis(v)),abs(E),abs(E2),abs(flux)])
            trace.append([j*end/count,*gains,m.eq[1]@y[1],m.eq[2]@y[2],E,E2])
        if j < count:
            y,v = step.advance(y,v)
    keys = ["hamiltonian", "momentum", "axis", "axis_rate", "energy", "pair_quadratic", "flux_change"]
    return dict(A=A, sign=sign, n=m.n, max_dt=max_dt, steps=count, duration=end, omega=m.freq.tolist(),
                initial_amplitudes=initial.tolist(), energy_scale=scale, initial_grid=off.tolist(),
                initial_check=dict(zip(keys,metrics[0])), maxima=dict(zip(keys,np.max(metrics,axis=0))),
                max_correction=step.max_delta, gain=gains.tolist(), trace=trace)
