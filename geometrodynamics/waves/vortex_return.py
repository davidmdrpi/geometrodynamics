"""Measure return to the launch wave and the current scalar and two-form energies."""

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.linalg import solve

from .vortex_packet import K, MU


def static_actions(modes, phase, time):
    """Exact linear evolution of the Galerkin system at unit launch action."""
    q, v = modes.packet(1., phase)
    x, u = (modes.normal.T@modes.inertia@np.stack([q, v]).T).T
    w = modes.tone
    c, s = np.cos(w*time), np.sin(w*time)
    y = modes.normal@(c*x+s*u/w)
    z = modes.normal@(c*u-s*w*x)
    n = modes.n
    wave = modes.wave@modes.M
    displacement = wave@(y[:n]-modes.lag@y[n:])
    momentum = wave@z[:n]
    Q = modes.form@modes.L@y[n:]
    P = modes.read@modes.inertia@z
    return ((modes.omega*displacement**2+momentum**2/modes.omega)/2,
            (modes.nu*Q**2+P**2/modes.nu)/2)


class Readout:
    """Independent quadrature on the smooth radial solution, with a fresh static drag solve."""

    def __init__(self, m, modes):
        self.m, self.modes = m, modes
        b = m.p["b"]
        top = np.arcsinh(m.p["end"]/b)
        z, weights = np.polynomial.legendre.leggauss(3*max(m.n, modes.n))
        t = top*(z+1)/2
        g = m.p["fields"](b*np.sinh(t))
        u = 2*(t/top)**2-1
        N = g["N"]
        self.N2 = N**2
        self.inv = g["R"]**-6
        self.weight = weights*top/2*b*np.cosh(t)*g["W"]*g["R"]**3/(N*modes.circle)
        # Only even variables are read. Interpolate with the original Neumann condition.
        coeff = m.rows[0][-1]
        self.value = cheb.chebval(u, coeff).T
        self.slope = (cheb.chebval(u, cheb.chebder(coeff, axis=0)).T
                      * (4*t/top**2*N/(b*np.cosh(t)))[:, None])
        self.basis = modes.basis(u)
        self.der = (cheb.chebval(u, cheb.chebder(modes.coeff, axis=0)).T
                    * (4*t/top**2*N/(b*np.cosh(t)))[:, None])
        self.wave = self.basis@modes.wave
        self.form = self.basis@modes.form
        self.drag = self.basis@(modes.lag@modes.form)

    def measure(self, y, v):
        """Return actions, positive sector energies, static-lapse energy and direct checks."""
        m, modes = self.m, self.modes
        s, w, r, phi, pi = y[[0, 1, 2, 6, 7]]@self.value.T
        pt, bt = v[6:]@self.value.T
        px, bx = y[6:]@self.slope.T
        vol = np.exp(w+3*r)
        inv = self.inv*np.exp(-6*r)
        N2 = self.N2*np.exp(2*s)
        weight = self.weight*vol
        # The launch-wave row of A^-1 X is wave^T X / omega^2 in the M inner product.
        q = (self.weight*self.wave)@(phi-m.aH*self.N2*self.inv*pi/modes.omega**2)
        k = weight@(self.wave*pt)
        Q = (self.weight*self.form*self.inv)@pi/m.m2
        P = weight@(self.drag*pt+self.form*inv*bt/m.m2)
        wave = (modes.omega*q*q+k*k/modes.omega)/2
        detector = (modes.nu*Q*Q+P*P/modes.nu)/2

        # Minimize the instantaneous potential over phi at fixed Pi.
        stiff = N2*(MU+m.aH**2*inv)
        A = (self.der.T*weight)@self.der+(self.basis.T*(weight*stiff))@self.basis
        rhs = self.basis.T@(weight*N2*inv*m.aH*pi)
        c = solve(A, rhs, assume_a="pos")
        f, fx = self.basis@c, self.der@c
        scalar = weight@(pt**2+(px-fx)**2+stiff*(phi-f)**2)/2
        form = weight@(inv*(bt**2+bx**2)/m.m2+fx**2+N2*(MU*f**2+inv*(pi-m.aH*f)**2))/2
        direct = self.direct_energy(y, v)
        static_lapse = m.packet_terms(y, v).sum()/(2*K*modes.circle)
        return wave, detector, scalar, form, direct, static_lapse

    def direct_energy(self, y, v):
        """Coordinate Hamiltonian on the evolution grid, before completing the square."""
        m = self.m
        px, bx, pt, bt, _, inv, _, scalar, flux = m.terms(y, v)
        density = px**2+pt**2+inv*(bx**2+bt**2)/m.m2+scalar+flux
        return (m.integral*np.exp(y[1]+3*y[2]))@density/(2*m.circle)
