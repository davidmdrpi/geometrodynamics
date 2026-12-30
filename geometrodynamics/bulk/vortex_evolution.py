"""Fixed unit winding, no twist. The real scalar magnitude evolves with the geometry."""

import numpy as np

from .two_flux_evolution import Radial, tail


class Vortex(Radial):
    """Sixth variable is delta g / W0, even at the regular axis and equator."""

    odd = Radial.odd + (False,)

    def _matter(self, g):
        self.g, self.gx = g["g"], self.N*g["dg"]
        self.U, self.dU, self.ddU = g["U"], g["dU"], g["ddU"]
        self.alpha = self.p["mass"]**2/(8*self.p["vev"]**2)
        self.wind = (self.N/self.W)**2

    def increments(self, y, v):
        z = y[5]
        return self.W*z, self.W*(self.D[5]@z+self.w*z), self.W*v[5]

    def remainder(self, j):
        return j*j*(self.ddU/2+self.alpha*j*(4*self.g+j))

    def rhs(self, y, v, constraints=False):
        base = super().rhs(y[:5], v[:5], constraints)
        s, w = y[:2]
        j, jx, jt = self.increments(y, v)
        g, gx = self.g, self.gx
        e, f = np.expm1(2*s), np.expm1(2*(s-w))
        K = self.N**2*(e*self.U+(1+e)*(self.dU*j+self.remainder(j)))
        J = self.wind*(f*g*g+(1+f)*j*(2*g+j))
        grad = jx*(2*gx+jx)
        if constraints:
            C, M = base
            return C-K-(J+grad+jt*jt)/2, M-(gx+jx)*jt
        dw, dr = K/2+J, K/2
        base[0] += (K+grad-jt*jt-dw-3*dr)/2
        base[1] += dw
        base[2] += dr
        z = y[5]
        vol = self.D[1]@(w+3*y[2])
        force = j*(self.ddU+4*self.alpha*j*(3*g+j))
        dz = (self.D2[5]@z+2*self.w*(self.D[5]@z)+self.wxx*z
              + ((self.w+3*self.r)*jx + vol*(gx+jx) - (v[1]+3*v[2])*jt
                 - self.wind*(f*g+(1+f)*j) - self.N**2*(e*self.dU+(1+e)*force))/self.W)
        return np.concatenate([base, dz[None]])

    def energies(self, y, v):
        kinetic, potential = super().energies(y[:5], v[:5])
        s, w, r = y[:3]
        j, jx, jt = self.increments(y, v)
        d = w+3*r-s
        l = d+2*s
        extra = (tail(d, self.gx**2, 2*self.gx*jx, jx*jx)
                 + self.wind*tail(l-2*w, self.g**2, 2*self.g*j, j*j)
                 + 2*self.N**2*tail(l, self.U, self.dU*j, self.remainder(j)))
        return np.array([kinetic+self.integral@(np.exp(d)*jt*jt), potential+self.integral@extra])
