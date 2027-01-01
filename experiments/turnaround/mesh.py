"""Fixed conformal coordinates on the original #434 cover."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

from geometrodynamics.waves.vortex_packet import Packet


class Grid:
    def __init__(self, p):
        self.p = p
        ell = np.linspace(0, p["end"], 16385)
        x = cumulative_simpson(1/p["fields"](ell)["N"], x=ell, initial=0.)
        self.end = x[-1]
        self.inverse = CubicSpline(x, ell, extrapolate=False)

    def matrices(self, m, x, odd=False):
        """Value and conformal derivative of a parent deviation at northern points."""
        ell = self.inverse(x)
        fields = self.p["fields"](ell)
        b = self.p["b"]
        top = np.arcsinh(self.p["end"]/b)
        y = np.arcsinh(ell/b)
        u = 2*(y/top)**2-1
        du = 4*y/top**2*fields["N"]/np.hypot(ell, b)
        coeff = m.rows[int(odd)][-1]
        f = np.polynomial.chebyshev.chebvander(u, m.n)
        df = f[:, :-1]@np.polynomial.chebyshev.chebder(coeff, axis=0)
        return fields, f@coeff, du[:, None]*df

    def sample(self, m, seed, x):
        """Physical fields with chi offset by pi/2. The potential itself is cyclic."""
        side = np.where(x <= self.end, 1., -1.)
        x = np.minimum(x, 2*self.end-x)
        if np.min(x) <= 0:
            raise ValueError("patch touches an axis")
        bg, f, df = self.matrices(m, x)
        _, odd, dodd = self.matrices(m, x, True)
        src = np.stack([seed["y"], seed["v"]])
        y, v = src@f.T
        dx = seed["y"]@df.T
        y[3:5], v[3:5] = src[:, 3:5]@odd.T
        dx[3:5] = seed["y"][3:5]@dodd.T
        N, W, R = [bg[k] for k in ("N", "W", "R")]
        wx = N*bg["dW"]/W
        y[:3] += np.log([N, W, R])
        dx[:3] += np.array([bg["dN"], wx, N*bg["dR"]/R])
        y[3] += bg["chi"]-np.pi/2
        dx[3] += N*bg["dchi"]
        dx[4] = N*W*bg["B"]+W**2*(dx[4]+2*wx*y[4])
        y[4] = 0.  # evolve only derivatives of the total Maxwell potential
        v[4] *= W**2
        dx[5] = N*bg["dg"]+W*(dx[5]+wx*y[5])
        y[5] = bg["g"]+W*y[5]
        v[5] *= W
        parity = np.where(np.array(Packet.odd)[:, None], side, 1.)
        return np.array([parity*y, parity*v, parity*side*dx])
