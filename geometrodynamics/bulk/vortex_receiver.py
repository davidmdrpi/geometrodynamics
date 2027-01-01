"""Evolve an equatorial neighborhood on spacelike slices of the round metric."""

import numpy as np

from geometrodynamics.waves.vortex_packet import K, MU, Packet, pull


def operators(size, speed, slope, step, odd, width=5):
    """D_x = N_static D_ell. Rows run from the equator toward the pole."""
    offsets = np.arange(-width, width+1)
    powers = np.vander(offsets/width, increasing=True).T
    a, b = np.linalg.solve(powers, np.eye(len(offsets))[:, 1:3]).T
    first, second = np.zeros((2, size, size))
    for i in range(size-width):
        j = i+offsets
        signs = np.where((j < 0) & odd, -1., 1.)
        factor = -speed[i]/(step*width)
        np.add.at(first[i], abs(j), signs*a*factor)
        np.add.at(second[i], abs(j), signs*b*2*factor**2)
    return first, second+slope[:, None]*first


class Receiver:
    """Absolute log metric, chi minus pi/2, delta A_theta, g, phi, Pi.

    Keep v as the original conformal time derivative throughout.
    The static proper distance is just a mesh label.
    """

    def __init__(self, p, cells, edge):
        if cells < 32 or not .3 <= edge <= .65:
            raise ValueError("receiver mesh")
        self.p, self.step = p, edge/cells
        u = np.arange(cells+6)/cells
        self.ell = p["end"]-edge*u
        bg = self.bg = p["fields"](self.ell)
        speed, slope = bg["N"], bg["dN"]
        self.even, self.odd = [operators(len(u), speed, slope, self.step, odd)
                               for odd in (False, True)]
        # t = t0 + eta f(x), f=(1-u²)^4 up to the frozen buffer.
        a = np.maximum(1-u*u, 0.)
        self.f = a**4
        self.fx = 8*u*a**3*speed/edge
        self.fxx = 8*(7*u*u-1)*a**2*(speed/edge)**2+slope*self.fx
        self.h, self.m2 = pull(p), p["mass_vector"]**2
        self.F, self.L = bg["wound"], bg["Lambda"]
        self.alpha, self.v2 = p["mass"]**2/(8*p["vev"]**2), p["vev"]**2
        self.ax = bg["B"]*bg["W"]*speed
        self.axx = self.ax*speed*(bg["dW"]/bg["W"]-3*bg["dR"]/bg["R"])

    def transfer(self, parent, seed):
        b, end = self.p["b"], self.p["end"]
        u = 2*(np.arcsinh(self.ell/b)/np.arcsinh(end/b))**2-1
        T = np.polynomial.chebyshev.chebvander(u, parent.n)
        mats = [T@row[-1] for row in parent.rows]
        z = np.array([[mats[int(o)]@a for o, a in zip(Packet.odd, seed[key])]
                      for key in ("y", "v")])
        bg = self.bg
        z[0, :3] += np.log([bg["N"], bg["W"], bg["R"]])
        z[0, 3] += bg["chi"]-np.pi/2
        z[:, 4] *= bg["W"]**2
        z[:, 5] *= bg["W"]
        z[0, 5] += bg["g"]
        z[:, 3:5, 0] = 0.
        return z

    def derivatives(self, a, order):
        z = a@self.even[order].T
        z[3:5] = a[3:5]@self.odd[order].T
        return z

    def sources(self, y, v, dx):
        """Sources in y_tt - y_xx on a conformal slice."""
        s, w, r, c, _, g, phi, pi = y
        st, wt, rt, ct, at, gt, pt, bt = v
        sx, wx, rx, cx, ax, gx, px, bx = dx
        space, time = wx+3*rx, wt+3*rt
        lapse, inv, gauge = np.exp(2*s), np.exp(-6*r), np.exp(-2*w)
        vacuum = lapse*(self.L+self.alpha*(g*g-self.v2)**2)
        H = 4*self.p["q2"]*lapse*inv
        curve = lapse*np.exp(-2*r)
        sigma = self.F*curve*np.cos(c)**2
        wind = lapse*gauge*g**2
        imbalance = pi-self.h*phi
        mass, flux = MU*lapse*phi**2, lapse*inv*imbalance**2
        vector = inv/self.m2*(bt**2-bx**2)
        field = gauge*(ax**2-at**2)
        W = wx*space-wt*time+(vacuum-H)/2+.75*field+wind+K*(mass/4-flux/2+.75*vector)
        R = rx*space-rt*time+(vacuum+H)/2-field/4+sigma-2*curve+K*(mass/4+flux/2-vector/4)
        S = (vacuum-H+field/2+self.F*(cx**2-ct**2)-W-3*R
             +wx**2+3*rx**2-wt**2-3*rt**2+gx**2-gt**2
             +K*(mass/2-flux+vector/2+px**2-pt**2))/2
        chi = space*cx-time*ct+1.5*curve*np.sin(2*c)
        A = (3*rx-wx)*ax+(wt-3*rt)*at
        G = space*gx-time*gt-lapse*g*(gauge+4*self.alpha*(g*g-self.v2))
        P = space*px-time*pt-lapse*(MU*phi-self.h*inv*imbalance)
        B = (wx-3*rx)*bx-(wt-3*rt)*bt-self.m2*lapse*imbalance
        return np.array([S, W, R, chi, A, G, P, B])

    def constraints(self, y, v, dx, dxx, vx):
        s, w, r, c, _, g, phi, pi = y
        st, wt, rt, ct, at, gt, pt, bt = v
        sx, wx, rx, cx, ax, gx, px, bx = dx
        lapse, inv, gauge = np.exp(2*s), np.exp(-6*r), np.exp(-2*w)
        curve = lapse*np.exp(-2*r)
        C = (-dxx[1]-3*dxx[2]-wx**2-6*rx**2-3*wx*rx+sx*(wx+3*rx)
             +st*(wt+3*rt)+3*rt*(wt+rt)+3*curve-lapse*(self.L+self.alpha*(g*g-self.v2)**2)
             -(4*self.p["q2"]*lapse*inv+gauge*(ax**2+at**2+lapse*g**2)+gx**2+gt**2
               +self.F*(3*curve*np.cos(c)**2+cx**2+ct**2)
               +K*(lapse*(MU*phi**2+inv*(pi-self.h*phi)**2)+px**2+pt**2
                   +inv*(bx**2+bt**2)/self.m2))/2)
        M = (-vx[1]-3*vx[2]+sx*(wt+3*rt)+st*(wx+3*rx)-wx*wt-3*rx*rt
             -self.F*cx*ct-gauge*ax*at-gx*gt-K*(px*pt+inv*bx*bt/self.m2))
        return np.array([C, M])

    def rhs(self, eta, z, check=False):
        y, v = z
        tilt = eta*self.fx
        if np.max(abs(tilt)) >= 1:
            raise ValueError("slice ceases to be spacelike")
        dx = self.derivatives(y, 0)-tilt*v
        vx = self.derivatives(v, 0)
        dxx = self.derivatives(y, 1)-2*tilt*vx-eta*self.fxx*v
        dx[4] += self.ax
        dxx[4] += self.axx
        acc = (dxx+self.sources(y, v, dx))/(1-tilt**2)
        acc[3:5, 0] = 0.
        if check:
            return self.constraints(y, v, dx, dxx+tilt**2*acc, vx-tilt*acc)
        return self.f*np.array([v, acc])

    def advance(self, eta, z, h):
        a = self.rhs(eta, z)
        b = self.rhs(eta+h/2, z+h*a/2)
        c = self.rhs(eta+h/2, z+h*b/2)
        d = self.rhs(eta+h, z+h*c)
        return z+h/6*(a+2*b+2*c+d)
