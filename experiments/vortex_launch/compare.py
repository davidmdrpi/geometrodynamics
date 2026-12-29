"""Independent numerical comparison of the integral solve and Packet.launch."""
import json

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

from experiments.closure_ledger.vortex_packet_probe import setup, Packet
from .certificate import HERE


def profiles(data, phase, count=8192, *, omit=None):
    """Static proper coordinate. Dots in the solution are conformal-time rates."""
    row = data["launches"][phase]
    ell = np.linspace(0., float(data["end"]), count+1)
    omega = np.pi/(2*ell[-1])
    theta = ell*omega
    k = np.arange(241)
    cos = np.cos(np.outer(k, theta))
    sin = np.sin(np.outer(k, theta))
    fields = data["base"]+row["slow"]+row["packet"]
    coeff = np.zeros((13, len(k)))
    for i, values in enumerate(fields):
        first = 2 if i in (1, 5) else int(i in (3, 8, 9))
        coeff[i, first::2] = values
    coeff[1, 0] = -coeff[1].sum()
    coeff[5, 0] = coeff[6].sum()-coeff[5].sum()
    l, w, r, c, G, fs, fw, fr, fc, fz, fg, q, b = coeff@cos
    dl, dw, dr, dc, dg, _, dfw, dfr, _, _, _, dq, _ = -(coeff*(k*omega))@sin
    ll, ww, rr = -(coeff[:3]*(k*omega)**2)@cos
    N, W, R = np.exp(l), sin[1]*np.exp(w)/omega, np.exp(r)
    g = G*sin[1]
    gx = N*(omega*cos[1]*G+sin[1]*dg)
    B = .005335967691207192/N/R**3
    F = 2.976083726075489
    vacuum = .022779176649979804+2480888.1301937094*(g*g-.000045346663813985004)**2
    H = .00028/R**6
    P = W*R**3
    a = N*dl
    cot = np.r_[0., omega/np.tan(theta[1:])]
    curvature = (3-1.5*F*np.cos(c)**2)/R**2
    C = N**2*(-ww-dw**2+omega**2-3*rr-6*dr**2-3*dw*dr-cot*(2*dw+3*dr)
              +curvature-vacuum-.5*(H+B**2+F*dc**2+(omega*G*np.exp(-w))**2))-.5*gx**2
    C[0] -= N[0]**2*(2*ww[0]+3*rr[0])
    defect = N**2*(-2*vacuum+2*H+B**2-4*(ll+dl**2+dl*(cot+dw+3*dr)))
    defect[0] -= 4*N[0]**2*ll[0]
    M = (N*(-dfw-3*dfr+dl*(fw+3*fr)+(cot+dw)*(fs-fw)+3*dr*(fs-fr)-F*dc*fc-B*W*fz)
         -gx*W*fg)

    # Diagnostic launches only. Either omission changes the #447 data.
    if omit == "momentum":
        M = np.zeros_like(M)
    elif omit == "hamiltonian":
        C, defect = np.zeros_like(C), np.zeros_like(defect)
    elif omit is not None:
        raise ValueError("unknown launch control")

    def integral(f):
        return cumulative_simpson(f/N, x=ell, initial=0.)

    def back(f):
        y = integral(f)
        return y-y[-1]

    z = np.zeros_like(ell)
    for _ in range(9):
        psi = N*back(z)
        d = N*z+a*psi
        u = N*np.exp(psi)*back(np.exp(-psi)/N*(M/4+d*fs-np.expm1(-2*psi)*N*B*W*fz/4))
        A = ((fs+u)*(fw+3*fr+4*u)+3*(fr+u)*(fw+fr+2*u)
             -.5*(F*fc**2+np.exp(-2*psi)*(W*fz)**2+(W*fg)**2))
        if phase:
            E = .09375*(np.exp(-8*psi)*q**2+np.exp(-2*psi)*b**2/R**6/7.094728915022598)
        else:
            E = .09375*N**2*(dq**2+(2.25*np.exp(2*psi)+.00056*np.exp(-4*psi)/R**6)*q**2)
        rem = (C+defect*psi-6*d*d-N**2*(vacuum*(np.expm1(2*psi)-2*psi)
               +.5*H*(np.expm1(-4*psi)+4*psi)+.5*B**2*(np.expm1(-2*psi)+2*psi))-E)
        speed2 = -integral(P*rem)[-1]/integral(P*A)[-1]
        z[1:] = integral(P*(rem+speed2*A))[1:]/(4*N[1:]*P[1:])
    y = np.zeros((8, len(ell)))
    y[:3] = psi
    v = np.zeros_like(y)
    v[:6] = -np.sqrt(speed2)*np.array([fs+u, fw+u, fr+u, fc, fz, fg])
    if phase:
        v[6:] = q*np.exp(-4*psi), b*np.exp(2*psi)
    else:
        y[6] = q
    return ell, y, v, dict(speed=-np.sqrt(speed2), derivative=max(abs(z)), residual_C=max(abs(C)),
                           residual_M=max(abs(M)), linear=max(abs(defect)))


def compare(data, p, modes, phase):
    n = data["launches"][phase]["n"]
    m = Packet(p, n)
    expected = m.launch(modes, .01*p["b"]**3, phase*np.pi/2, -1)
    ell, y, v, out = profiles(data, phase)
    diff = abs(CubicSpline(ell, np.array([y, v]), axis=-1)(m.ell)-expected)
    out.update(n=n, y=diff[0].max(axis=1).tolist(), v=diff[1].max(axis=1).tolist())
    return out


if __name__ == "__main__":
    data = json.loads((HERE/"data.json").read_text())
    p, modes = setup()
    print(json.dumps([compare(data, p, modes, i) for i in (0, 1)], indent=2))
