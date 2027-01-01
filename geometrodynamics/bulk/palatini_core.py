"""Six-dimensional symmetric-Ricci EiBI gravity on the projected R² × S³ cores.

The two expansion variables stored in the state are auxiliary proper rates.
All matter velocities use physical proper time. Both use the same length unit.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from geometrodynamics.waves.vortex_packet import K, MU
from .lovelock_core import Core


# D = 1 + epsilon * (rho, -p_plane, -p_sphere).
STRESS = np.array([[1, 1, 3, 1, 1, 1], [-1, 1, 3, -1, 1, -1],
                   [-1, 1, 1, 1, -1, 1]])
MULT = np.array([1., 2., 3.])
VOL = np.array([1., 1., 1., 3.])
WEIGHTS = np.array([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, -6], [0, 0, -2, 0]])
TIME = VOL+WEIGHTS-[2, 0, 0, 0]
SPACE = VOL+WEIGHTS-[0, 2, 0, 0]
POT = VOL+np.array([[0, 0, 0, 0], [0, 0, 0, -2], [0, 0, 0, -6]])


def deformation(stress, eps):
    """Return D, Omega and mixed Ricci eigenvalues of q, stable at eps=0."""
    d = 1+eps*stress
    if np.min(d.real) <= 0:
        raise ValueError("nonpositive determinant factor")
    logs = np.log1p(eps*stress)
    log_c = MULT@logs/4
    # Avoid cancellation for tiny complex-step perturbations of the real part.
    c = np.exp(log_c)
    trace = np.expm1(log_c)/eps if eps else MULT@stress/4
    return d, c/d, (trace-stress)/c


def hessian(d, eps, k, b, potential):
    """Hessian of eps times the local action at fixed q, including radial shift."""
    diag = np.diag(2*d[[0, 1, 1, 2]]*VOL)-np.outer(VOL, VOL)
    diag += eps*((TIME.T*(k*k/2))@TIME-(SPACE.T*(b*b/2))@SPACE
                 -(POT.T*potential)@POT)
    m = np.zeros((5, 5))
    m[:4, :4] = diag
    m[4, 4] = -d[0]+eps*(b@b)
    return m


def matter_blocks(m, eps, k, b):
    """K, G, and mixed block J for the reduced radial matter Lagrangian."""
    mixed = np.block([[TIME.T*k, -SPACE.T*b], [-b[None], -k[None]]])
    reduced = np.diag([1.]*4+[-1.]*4)-eps*mixed.T@np.linalg.solve(m, mixed)
    return reduced[:4, :4], -reduced[4:, 4:], reduced[:4, 4:]


def speeds(kinetic, gradient, mixed):
    """Frequency/physical wavenumber. Positive K,G suffice for real roots."""
    mat = np.linalg.solve(kinetic, np.hstack([mixed+mixed.T, gradient]))
    values = np.linalg.eigvals(np.vstack([mat, np.eye(4, 8)]))
    if max(abs(values.imag)) > 1e-7:
        raise ValueError("complex matter characteristics")
    return np.sort(values.real)


def kretschmann(h, j, u, v, curvature):
    return 4*(h**4+6*(h*j)**2+3*(j*j+curvature)**2+2*u*u+3*v*v)


@dataclass(frozen=True)
class Palatini:
    matter: Core
    eps: float
    initial_plane: float

    @classmethod
    def project(cls, p, entry, eps):
        core, state = Core.project(p, entry, 0.)
        model = cls(core, eps, float(entry["positions"][0][0]))
        h, j = state[2:4].copy()

        def residual(pt):
            state[7] = pt
            _, _, omega, ricci, matrix, offset = model.map(state)
            state[2:4] = (matrix@[h, j]+offset)/np.sqrt(omega[0])
            return model.constraint(state, omega, ricci)[0]

        pt = state[7]
        root = brentq(residual, .9*pt, 1.1*pt, xtol=1e-14)
        residual(root)
        return model, np.r_[state, np.zeros(3)]

    def terms(self, y):
        m = self.matter
        w, r, _, _, chi, ct, phi, pt, pi, electric = y[:10]
        radius = m.radius*np.exp(r)
        l2 = m.length**2
        j = pi-m.h*phi
        kinetic = (m.F*ct**2+K*pt**2)/2
        vacuum = l2*(m.vacuum+K*MU*phi**2/2)
        sigma = m.F*l2*np.sin(chi)**2/(2*radius**2)
        mag = m.magnetic**2*np.exp(-4*w)/2
        wall = l2*(4*m.q2+K*j*j)/(2*radius**6)
        dual = K*electric**2/2
        terms = np.array([kinetic, vacuum, sigma, mag, wall, dual])
        chi_force = -1.5*l2*np.sin(2*chi)/radius**2
        phi_force = -l2*(MU*phi-m.h*j/radius**6)
        pi_rate = m.m*radius**3*electric
        e_force = -m.m*l2*j/radius**3
        # Time derivative is affine in h, j (physical plane and sphere rates).
        rates = np.array([[-4*kinetic, -6*kinetic, m.F*ct*chi_force+K*pt*phi_force],
                          [0, 0, K*l2*MU*phi*pt],
                          [0, -2*sigma, -m.F*ct*chi_force/3],
                          [-4*mag, 0, 0],
                          [0, -6*wall, K*l2*j*(pi_rate-m.h*pt)/radius**6],
                          [-4*dual, 0, K*electric*e_force]])
        return terms, rates, (chi_force, phi_force, pi_rate, e_force)

    def map(self, y):
        terms, rates, forces = self.terms(y)
        d, omega, ricci = deformation(STRESS@terms, self.eps)
        logd = self.eps*(STRESS@rates)/d[:, None]
        correction = (MULT@logd/4-logd[1:])/2
        return terms, forces, omega, ricci, np.eye(2)+correction[:, :2], correction[:, 2]

    def constraint(self, y, omega, ricci):
        h, j = y[2:4]
        curvature = (self.matter.length/self.matter.radius)**2*np.exp(-2*y[1])/omega[2]
        source = (-ricci[0]+2*ricci[1]+3*ricci[2])/2
        return h*h+6*h*j+3*(j*j+curvature)-source, source

    def physical(self, y):
        _, _, omega, _, matrix, offset = self.map(y)
        return np.linalg.solve(matrix, np.sqrt(omega[0])*y[2:4]-offset)

    def flow(self, y, *, clock=False):
        """Physical proper-time derivative, including two coordinate light distances."""
        _, forces, omega, ricci, matrix, offset = self.map(y)
        lapse = np.sqrt(omega[0])
        h, j = np.linalg.solve(matrix, lapse*y[2:4]-offset)
        a, b = y[2:4]
        th = 2*a+3*b
        friction = 2*h+3*j
        intrinsic = (self.matter.length/self.matter.radius)**2*np.exp(-2*y[1])
        light = self.matter.length/self.initial_plane*np.exp(-y[0])
        dy = np.array([h, j, lapse*(ricci[1]-th*a),
                       lapse*(ricci[2]-th*b-2*intrinsic/omega[2]),
                       y[5], forces[0]-friction*y[5], y[7], forces[1]-friction*y[7],
                       forces[2], forces[3]-2*h*y[9],
                       1., light, light*lapse/np.sqrt(omega[1])])

        if not clock:
            return dy
        rate = -th*lapse
        if rate <= 0:
            raise ValueError("auxiliary volume clock")
        return dy/rate

    def rhs(self, clock, y):
        return self.flow(y, clock=True)

    def algebra(self, y):
        terms = self.terms(y)[0]
        d = 1+self.eps*(STRESS@terms)
        k = np.array([np.sqrt(self.matter.F)*y[5], np.sqrt(K)*y[7], np.sqrt(K)*y[9], 0.])
        b = np.array([0., 0., 0., self.matter.magnetic*np.exp(-2*y[0])])
        m = hessian(d, self.eps, k, b, terms[[1, 2, 4]]*[1, 3, 1])
        return d, m, k, b

    def diagnostics(self, y):
        _, _, omega, ricci, matrix, _ = self.map(y)
        d, m, k, b = self.algebra(y)
        kinetic, gradient, mixed = matter_blocks(m, self.eps, k, b)
        ck, cg = np.linalg.eigvalsh(kinetic)[0], np.linalg.eigvalsh(gradient)[0]
        dy = self.flow(y)
        h, j = dy[:2]
        u, v = self.physical(y+1e-20j*dy).imag/1e-20+np.array([h*h, j*j])
        a, z = y[2:4]
        intrinsic = (self.matter.length/self.matter.radius)**2*np.exp(-2*y[1])
        curv = kretschmann(h, j, u, v, intrinsic)
        uq, vq = dy[2:4]/np.sqrt(omega[0])+np.array([a*a, z*z])
        qcurv = kretschmann(a, z, uq, vq, intrinsic/omega[2])
        residual, rho = self.constraint(y, omega, ricci)
        characteristic = speeds(kinetic, gradient, mixed) if min(ck, cg) > 0 else None
        return dict(plane=np.exp(y[0]), radius=np.exp(y[1]), rates=[h, j, h+3*j, a+3*z],
                    contraction=-2*a-3*z, q_plane=self.initial_plane*np.exp(y[0])*np.sqrt(omega[1]),
                    curvature=curv, auxiliary=qcurv, null=h*h-u+3*(h*j-v),
                    d=d.tolist(), hessian=min(abs(np.linalg.eigvalsh(m))),
                    det_rate=np.linalg.det(matrix), kinetic=ck, gradient=cg,
                    waves=None if characteristic is None else characteristic.tolist(),
                    gravity=np.sqrt(d[1:]/d[0]).tolist(), error=abs(residual/rho),
                    elapsed=y[10], light=y[11], graviton=y[12])
