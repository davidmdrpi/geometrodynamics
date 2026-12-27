"""Curvature and compact-orbit diagnostics for the round six-dimensional neck."""

import numpy as np

from geometrodynamics.waves.vortex_packet import K


def kretschmann(base, circle, sphere, mixed, angular):
    """Orthonormal sectional curvatures and the two Lorentzian base Hessians."""
    def square(h):
        tt, tx, xx = h
        return tt**2+xx**2-2*tx**2

    return 4*(base**2+square(circle)+3*square(sphere)+3*mixed**2+3*angular**2)


def expansions(lapse, time, space):
    """Future null expansions of W R³, with null normals normalized to dot product -2."""
    return (time+space)/lapse, (time-space)/lapse


def geometry(m, y, v):
    """Compute invariants directly from the metric and compare its Ricci scalar to matter."""
    s, w, r, c, z = y[:5]
    st, wt, rt, ct, zt = v[:5]
    dx, dxx = m.derivatives(y)
    sx, wx, rx = dx[:3]+np.array([m.a, m.w, m.r])
    stt, wtt, rtt = m.rhs(y, v)[:3]
    vtx = m.D[0]@v[1:3].T
    N, W, R = m.N*np.exp(s), m.W*np.exp(w), m.R*np.exp(r)
    a2 = N**-2
    # Static x derivatives from the three background Einstein equations.
    rest = (m.L+m.U)*m.N**2/2
    three, two = m.N**2*m.h/2, m.B**2/4
    ax = -m.a*(m.w+3*m.r)-rest+three+two
    rxx = (m.N**2*(2-m.F*np.sin(m.chi)**2)/m.R**2-rest-three+two
           -m.r*(m.w+3*m.r))
    base = a2*(stt-ax-dxx[0])

    def hessian(t, x, tt, tx, xx):
        return (a2*(tt+t*t-st*t-sx*x), a2*(tx+(t-st)*x-sx*t),
                a2*(xx-st*t-sx*x))

    circle = hessian(wt, wx, wtt, vtx[:, 0], m.wxx+dxx[1]+dx[1]*(2*m.w+dx[1]))
    sphere = hessian(rt, rx, rtt, vtx[:, 1], rxx+dxx[2]+rx**2)
    mixed = a2*(wt*rt-wx*rx)
    angular = R**-2+a2*(rt**2-rx**2)
    curve = kretschmann(base, circle, sphere, mixed, angular)
    ricci = (2*base+2*(circle[0]-circle[2])+6*(sphere[0]-sphere[2])+6*mixed+6*angular)
    # Separate trace check. Both three-form field strengths are traceless in six dimensions.
    px, bx, pt, bt, _, inv, _, scalar, _ = m.terms(y, v)
    j, jx, jt = m.increments(y, v)
    grad = m.B+m.W*(dx[4]+2*m.w*z)
    matter = (3*(m.L+m.U+m.dU*j+m.remainder(j)) + ((m.g+j)/W)**2
              + 3*m.F*np.sin(m.chi+c)**2/R**2
              + a2*((m.gx+jx)**2-jt**2+m.F*((m.c+dx[3])**2-ct**2)
                    + np.exp(-2*w)*(grad**2-(m.W*zt)**2)/2
                    + K*(px**2-pt**2+1.5*scalar+inv*(bt**2-bx**2)/(2*m.m2))))
    plus, minus = expansions(N, wt+3*rt, wx+3*rx)
    return dict(K=curve, ricci=ricci, trace_error=ricci-matter, angular=angular, mixed=mixed,
                plus=plus, minus=minus, R=R, W=W, N=N)


def rk4(m, y, v, h):
    """Classical RK4 for an acceleration depending on both fields and rates."""
    k = m.rhs(y, v)
    u = v+h/2*k
    l = m.rhs(y+h/2*v, u)
    z = v+h/2*l
    o = m.rhs(y+h/2*u, z)
    f = m.rhs(y+h*z, v+h*o)
    return y+h*v+h*h/6*(k+l+o), v+h/6*(k+2*l+2*o+f)


class Radau5:
    """Three-stage Radau IIA with a fixed background acceleration Jacobian."""

    def __init__(self, model, h):
        self.model = model
        j = np.sqrt(6.)
        self.H = h*np.array([[(88-7*j)/360, (296-169*j)/1800, (-2+3*j)/225],
                             [(296+169*j)/1800, (88+7*j)/360, (-2-3*j)/225],
                             [(16-j)/36, (16+j)/36, 1/9]])
        self.H2 = self.H@self.H
        self.c = self.H.sum(axis=1)
        # Eliminate stage velocities. Diagonalizing H² reduces the simplified
        # Newton system to one real solve and one conjugate pair per iteration.
        values, V = np.linalg.eig(self.H2)
        i, j = values.imag.argmax(), abs(values.imag).argmin()
        L = model.matrix
        eye = np.eye(len(L))
        self.real = np.linalg.inv(eye-values[j].real*L)
        self.pair = np.linalg.inv(eye-values[i]*L)
        self.v1, self.v2 = np.linalg.inv(V)[[j, i]]
        self.p1, self.p2 = V[:, j].real, V[:, i]*2
        self.max_delta = 0.

    def advance(self, y, v):
        b = y+self.c[:, None, None]*v
        Y, W = b, np.broadcast_to(v, b.shape)
        k = np.zeros((3, v.size))
        for it in range(20):
            e = np.array([self.model.rhs(u, w) for u, w in zip(Y, W)]).reshape(k.shape)-k
            u = self.real@(self.v1.real@e)
            w = self.pair@(self.v2@e)
            delta = self.p1[:, None]*u+(self.p2[:, None]*w).real
            k += delta
            Y = b+(self.H2@k).reshape(b.shape)
            W = v+(self.H@k).reshape(b.shape)
            norm = abs(delta).max()
            if norm < 1.e-10 or (it == 19 and norm < 2.e-9):
                self.max_delta = max(self.max_delta, norm)
                return Y[-1], W[-1]
        raise RuntimeError(f"Radau acceleration correction {norm:g}")
