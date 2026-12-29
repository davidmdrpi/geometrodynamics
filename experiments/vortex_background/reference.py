"""Absolute Fourier reference for evolving the two #447 constrained launches."""
import json

import numpy as np

from experiments.vortex_launch.certificate import HERE

F = 2.976083726075489
LAM = .022779176649979804
ALPHA = 2480888.1301937094
VEV2 = .000045346663813985004
Q2 = .00007
M2 = 7.094728915022598
FLUX = .005335967691207192


class Fourier:
    """Proper-distance fields. Evaluate W and g through their regular factors."""

    def __init__(self, data):
        self.end = float(data["end"])
        self.omega = np.pi/(2*self.end)
        self.k = np.arange(241)
        self.coeff = np.zeros((5, len(self.k)))
        for i, values in enumerate(data["base"]):
            first = 2 if i == 1 else int(i == 3)
            self.coeff[i, first::2] = values
        self.coeff[1, 0] = -self.coeff[1].sum()

    def fields(self, ell):
        om = self.omega
        theta = om*ell
        k = self.k*om
        cos = np.cos(np.outer(self.k, theta))
        sin = np.sin(np.outer(self.k, theta))
        l, w, r, c, G = self.coeff@cos
        dl, dw, dr, dc, dG = -(self.coeff*k)@sin
        ll, ww, rr, cc, GG = -(self.coeff*k**2)@cos
        # w(0)=0. Evaluate w/sin²(theta) without a subtraction at the axis.
        j = self.k[1:121, None]
        ratio = j*np.sinc(j*theta/np.pi)/np.sinc(theta/np.pi)
        reg = -2*self.coeff[1, 2::2]@(ratio**2)
        w = reg*sin[1]**2
        N, W, R = np.exp(l), sin[1]*np.exp(w)/om, np.exp(r)
        g = sin[1]*G
        dg = om*cos[1]*G+sin[1]*dG
        dW = np.exp(w)*cos[1]+W*dw
        cot = np.divide(om*cos[1], sin[1], out=np.zeros_like(w), where=theta != 0)

        def polar(first, second):
            return np.where(theta == 0, second, cot*first)

        W2 = ww+dw*dw-om**2+2*polar(dw, ww)
        B = FLUX/N/R**3
        H = 4*Q2/R**6
        U = ALPHA*(g*g-VEV2)**2
        V = LAM+U
        wind = (om*G*np.exp(-w))**2
        curvature = (F*np.cos(c)**2-2)/R**2
        C = (-W2-3*rr-6*dr**2-3*(dw*dr+polar(dr, rr))-1.5*curvature
             -V-.5*(H+B**2+F*dc**2+wind+dg**2))

        # Evaluate the absolute wave accelerations divided by N².
        cw = (V-H)/2+.75*B**2+wind
        cr = (V+H)/2-.25*B**2+curvature
        wtt = W2+dw*(dl+3*dr)+polar(dl+3*dr, ll+3*rr)+cw
        rtt = rr+(dl+dw+3*dr)*dr+polar(dr, rr)+cr
        stt = ll+dl**2+(V-H+B**2/2+F*dc**2+dg**2-cw-3*cr)/2-3*(
            dw*dr+polar(dr, rr)+dr**2)
        ctt = cc+(dl+dw+3*dr)*dc+polar(dc, cc)+1.5*np.sin(2*c)/R**2
        # (1-exp(-2w))/sin²(theta), including the removable limit.
        quotient = np.divide(-np.expm1(-2*w), sin[1]**2, out=2*reg, where=theta != 0)
        gtt = om*np.exp(-w)*(GG+3*polar(dG, GG)+(dl+dw+3*dr)*dG
                             +G*(om**2*(quotient-2)+polar(dl+dw+3*dr, ll+ww+3*rr)
                                 -4*ALPHA*(g*g-VEV2)))
        zero = np.zeros_like(w)
        # R³ A_x/W is constant, so the Maxwell source vanishes.
        acc = N**2*np.array([stt, wtt, rtt, ctt, zero, gtt, zero, zero])
        return dict(N=N, W=W, R=R, chi=np.pi/2+c, g=g, dN=N*dl, dW=dW, ddW=W*W2,
                    dR=R*dr, dchi=dc, dg=dg, B=B, H=np.sqrt(2*H), U=U,
                    dU=4*ALPHA*g*(g*g-VEV2), ddU=4*ALPHA*(3*g*g-VEV2),
                    Lambda=LAM, wound=F, acceleration=acc, hamiltonian=N**2*C)

    def space(self):
        return dict(fields=self.fields, end=self.end, q2=Q2, b=np.exp(self.coeff[2].sum()),
                    lapse=np.exp(self.coeff[0].sum()), vev=np.sqrt(VEV2),
                    mass=np.sqrt(8*ALPHA*VEV2), mass_vector=np.sqrt(M2), analytic_axis=True)


def space():
    return Fourier(json.loads((HERE/"data.json").read_text())).space()
