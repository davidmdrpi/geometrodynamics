"""Scalar and dual massive two-form on the dynamical round vortex space."""

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.linalg import eigh, lu_factor, lu_solve
from scipy.optimize import brentq

from geometrodynamics.bulk.smooth_neck import GRAVITY as K
from geometrodynamics.bulk.vortex_evolution import Vortex
from geometrodynamics.waves.flux_exchange import COUPLING

MU = 1.5**2


def pull(p):
    return 2*COUPLING*np.sqrt(p["q2"])


class Modes:
    """Independent weak formulation in a regular Neumann basis. Pi is the electric flux.

    ``shift(u)`` gives static changes of log N, log W and log R at the Chebyshev points u. The
    conformal coordinate stays, so N only changes where it multiplies a potential.
    """

    def __init__(self, p, n, mass=None, shift=None):
        self.p, self.n = p, n
        b, end = p["b"], p["end"]
        self.circle = p["fields"](np.array([end]))["W"][0]
        top = np.arcsinh(end/b)
        nodes, weight = np.polynomial.legendre.leggauss(3*n)
        t = top*(nodes+1)/2
        f = p["fields"](b*np.sinh(t))
        N, R = f["N"], f["R"]
        # T_j - (j/n)^2 T_n has zero slope at +1. The axis is even in t.
        self.coeff = np.vstack([np.eye(n), -(np.arange(n)/n)**2])
        u = 2*(t/top)**2-1
        T = self.basis(u)
        D = cheb.chebval(u, cheb.chebder(self.coeff, axis=0)).T
        D *= (4*t/top**2*N/(b*np.cosh(t)))[:, None]
        s, x, r = np.zeros(3) if shift is None else shift(u)
        R = R*np.exp(r)
        w = weight*top/2*b*np.cosh(t)*f["W"]*np.exp(x)*R**3/(N*self.circle)
        N = N*np.exp(s)

        def gram(m, a):
            return (m.T*a)@m

        a = pull(p)
        self.M = gram(T, w)
        self.F = gram(T, w/R**6)
        self.B = gram(T, w*N**2/R**6)
        self.G = gram(D, w/R**6)
        self.A = gram(D, w)+MU*gram(T, w*N**2)+a*a*self.B
        self.X = a*self.B
        self.lag = np.linalg.solve(self.A, self.X)
        waves, shape = eigh(self.A, self.M)
        self.omega, self.wave = np.sqrt(waves[0]), shape[:, 0]
        if T[-1]@self.wave < 0:
            self.wave *= -1
        if mass is None:
            low = self.omega
            for _ in range(24):
                if self.detect(low)*self.detect(1.1*low) <= 0:
                    break
                low *= 1.1
            else:
                raise ValueError("no lowest avoided crossing found")
            mass = brentq(self.detect, low, 1.1*low)
        self.imbalance = self.detect(mass)
        self.time = np.pi/(self.tone[1]-self.tone[0])

    def basis(self, nodes):
        return cheb.chebval(nodes, self.coeff).T

    def detect(self, mass):
        self.mass = mass
        B, self.L = self.B+self.G/mass**2, self.F/mass**2
        dressed, form = eigh(B-self.X.T@self.lag, self.L)
        self.nu, self.form = np.sqrt(dressed[0]), form[:, 0]
        zero = self.M*0
        self.inertia = np.block([[self.M, zero], [zero, self.L]])
        stiff = np.block([[self.A, -self.X], [-self.X.T, B]])
        values, self.normal = eigh(stiff, self.inertia)
        self.tone = np.sqrt(values)
        self.read = np.r_[self.lag@self.form, self.form]
        share = (self.nu*(self.form@self.L@self.normal[self.n:])/self.tone)**2
        return share[0]-share[1]

    def packet(self, J, phase):
        q = np.sqrt(2*J/self.omega)*np.cos(phase)*self.wave
        v = -np.sqrt(2*J*self.omega)*np.sin(phase)*self.wave
        # Empty dressed detector requires P_Pi = -lag^T P_phi.
        u = -np.linalg.solve(self.L, self.lag.T@(self.M@v))
        return np.r_[q, q*0], np.r_[v, u]

    def static(self, J, phase, time):
        q, v = self.packet(J, phase)
        x, u = (self.normal.T@self.inertia@np.stack([q, v]).T).T
        w = self.tone
        energy = (np.dot(w*x, w*x)+np.dot(u, u))/2
        c, s = np.cos(w*time), np.sin(w*time)
        y = self.normal@(c*x+s*u/w)
        z = self.normal@(c*u-s*w*x)
        Q = self.form@self.L@y[self.n:]
        P = self.read@self.inertia@z
        return energy, (self.nu*Q**2+P**2/self.nu)/(2*J)


class Packet(Vortex):
    """Full round metric and matter with two additional even fields phi and Pi."""

    odd = Vortex.odd+(False, False)

    def _matter(self, g):
        super()._matter(g)
        self.background_acc = g.get("acceleration")
        self.background_C = g.get("hamiltonian")
        self.aH = pull(self.p)
        self.m2 = self.p["mass_vector"]**2
        self.circle = self.p["fields"](np.array([self.p["end"]]))["W"][0]

    def terms(self, y, v):
        phi, pi = y[6:]
        px, bx = self.D[6]@phi, self.D[7]@pi
        pt, bt = v[6:]
        lapse2 = self.N**2*np.exp(2*y[0])
        inv = np.exp(-6*y[2])/self.R**6
        electric = pi-self.aH*phi
        scalar = MU*lapse2*phi**2
        flux = lapse2*inv*electric**2
        return px, bx, pt, bt, lapse2, inv, electric, scalar, flux

    def rhs(self, y, v, constraints=False):
        base = super().rhs(y[:6], v[:6], constraints)
        px, bx, pt, bt, lapse2, inv, electric, scalar, flux = self.terms(y, v)
        if constraints:
            C, M = base
            if self.background_C is not None:
                C = C+self.background_C
            energy = scalar+flux+px**2+pt**2+inv/self.m2*(bx**2+bt**2)
            return C-K*energy/2, M-K*(px*pt+inv/self.m2*bx*bt)
        vector = inv/self.m2*(bt**2-bx**2)
        dw = K*(scalar/4-flux/2+3*vector/4)
        dr = K*(scalar/4+flux/2-vector/4)
        trace = K*(scalar/2-flux+vector/2+px**2-pt**2)
        base[0] += (trace-dw-3*dr)/2
        base[1] += dw
        base[2] += dr
        wx = self.w+self.D[1]@y[1]
        rx = self.r+self.D[2]@y[2]
        phi = (self.D2[6]@y[6]+(wx+3*rx)*px-(v[1]+3*v[2])*pt
               - lapse2*(MU*y[6]-self.aH*inv*electric))
        pi = (self.D2[7]@y[7]+(wx-3*rx)*bx-(v[1]-3*v[2])*bt
              - self.m2*lapse2*electric)
        result = np.concatenate([base, phi[None], pi[None]])
        if self.background_acc is not None:
            result += self.background_acc
        return result

    def packet_terms(self, y, v):
        px, bx, pt, bt, _, inv, _, scalar, flux = self.terms(y, v)
        weight = self.integral*np.exp(y[1]+3*y[2]-y[0])
        return K*np.array([weight@(pt**2+inv/self.m2*bt**2),
                           weight@(scalar+flux+px**2+inv/self.m2*bx**2)])

    def _support_energies(self, y, v):
        result = super().energies(y[:6], v[:6])
        if self.background_C is not None:
            # The integrated-by-parts formula omits the constant and first
            # variation. Restore both when the reference is off equilibrium.
            j = y[1]+3*y[2]-y[0]
            linear = self.rhs(1.e-25j*y, np.zeros_like(v), True)[0].imag/1.e-25
            result[1] -= 2*self.integral@((1+j)*self.background_C+linear)
        return result

    def energies(self, y, v):
        return self._support_energies(y, v)+self.packet_terms(y, v)

    def detector(self, modes, y, v):
        # Static displacement and instantaneous canonical momenta, per #428.
        form = modes.basis(self.nodes)@modes.form
        drag = modes.basis(self.nodes)@(modes.lag@modes.form)
        weight = self.integral/self.circle
        Q = weight@(form*y[7]/(self.m2*self.R**6))
        P = weight@(drag*np.exp(y[1]+3*y[2])*v[6]
                    + form*np.exp(y[1]-3*y[2])*v[7]/(self.m2*self.R**6))
        return (modes.nu*Q**2+P**2/modes.nu)/2

    def launch(self, modes, J, phase, sign):
        """Solve the constraints at fixed packet canonical data and zero free fast velocity."""
        if J <= 0 or sign not in (-1, 1):
            raise ValueError("positive action and a velocity sign required")
        q, k = modes.packet(J, phase)
        T = modes.basis(self.nodes)
        y = np.zeros_like(self.modes[0])
        y[6:] = q.reshape(2, -1)@T.T
        rates = k.reshape(2, -1)@T.T
        return self.balance(y, rates, self.modes[0], sign)

    def balance(self, y, rates, direction, sign):
        """Project a specified packet and support velocity onto the grid constraints."""
        if sign not in (-1, 1):
            raise ValueError("need a velocity sign")
        y = y.copy()
        slow = direction.copy()
        slow[0] -= self.axis(slow)
        zero = np.zeros_like(y)
        norm = self._support_energies(zero, slow)[0]
        if norm >= 0:
            raise ValueError("negative kinetic direction required")
        n = self.n
        basis = np.zeros((n, *y.shape), complex)
        basis[:, :3] = 1j*1e-25*np.eye(n)[:, None, :]
        h = np.array([self.rhs(z, zero, True)[0].imag for z in basis]).T/1e-25
        p = np.array([self.rhs(zero, z, True)[1].imag for z in basis]).T/1e-25
        h_inv = lu_factor(np.block([[h, np.ones((n, 1))], [self.eq[0, None, :], np.zeros((1, 1))]]))
        p_inv = lu_factor(np.vstack([p[:-1], self.eq[0]]))
        v = zero.copy()
        v[6:] = rates
        v += sign*np.sqrt(-self.packet_terms(y, v).sum()/norm)*slow
        for _ in range(10):
            C, M = self.rhs(y, v, True)
            y[:3] -= lu_solve(h_inv, np.r_[C, 0])[:-1]
            v[:3] -= lu_solve(p_inv, np.r_[M[:-1], 0])
            v[6:] = rates*np.exp([-y[1]-3*y[2], -y[1]+3*y[2]])
            # Rescale only the gravitational and support velocities.
            kinetic, potential = self._support_energies(y, v)
            ratio = -(potential+self.packet_terms(y, v).sum())/kinetic
            if not ratio > 0:
                raise ValueError("cannot balance the packet")
            v[:6] *= np.sqrt(ratio)
        return y, v
