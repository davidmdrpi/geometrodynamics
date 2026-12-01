"""A two-time global selection constraint on #382's two-assembly splitter.

#382 drives two matched radiative assemblies through a splitter from one source port.
Its history is unique given the source, and a balanced split gives both records or
none. In a closed two-time history the splitter's second, orthogonal input port is not
fixed by the local source: it carries whatever field arrives from the rest of the
history. Call that complex amplitude w, with the same carrier and envelope as the
source amplitude s.

The extension is linear. Each output energy is a Hermitian form in v = (s, w):
E_i = omega_obs * v^dagger M_i v, with i in {left load, right load, escape port,
orthogonal port}. Energy accounting requires M_left + M_right + M_escape + M_orth = 1.

Two selection rules apply the global final condition "exactly one pointer record"
(#367 barrier energy 2, ideal lossless handoff, ties within 1e-9 counted as no
crossing):
* measure-weighted: w is drawn from a phase-invariant prior, either a circular Gaussian
  of mean action sigma2 or a fixed modulus |w|^2 = sigma2 with uniform phase. Histories
  without exactly one record are excluded and the rest renormalized;
* least action: of the admitted histories, the one with the smallest hidden-port action
  |w|^2 is selected, in the variational spirit of #367.
"""
from __future__ import annotations

import numpy as np

from .collective_receiver import K
from .radiative_split import GAMMA, LOAD, seam, spectrum

BARRIER = 2.0
TIE = 1e-9


def response(pair, angle, boundary, duration, load=LOAD, dt=.25, pad=4096):
    """Hermitian 2x2 forms (in s, w) for the left and right loads and both output ports."""
    omega, weight = spectrum(duration, dt, pad)
    gamma = GAMMA*np.array(pair)[:, None]
    c = np.array([np.cos(angle*np.pi), np.sin(angle*np.pi)])[:, None]
    cp = np.array([-np.sin(angle*np.pi), np.cos(angle*np.pi)])[:, None]
    rho, h = seam(boundary)
    t = np.sqrt(1-rho**2)
    velocity = np.sqrt(2*gamma)*1j*omega/(1-omega**2+1j*omega*(gamma+load))
    reflection = 1-np.sqrt(2*gamma)*velocity
    bright = np.sum(c**2*reflection, axis=0)
    cross = np.sum(c*cp*reflection, axis=0)
    denom = 1-rho*h*bright
    # Incident circulating amplitude x = xs*s + xw*w, from x = t s + rho h c^T y.
    xs, xw = t/denom, rho*h*cross/denom
    # Arm inputs u_i = c_i x + cp_i w, outputs y_i = r_i u_i.
    us, uw = c*xs, c*xw+cp
    ys, yw = reflection*us, reflection*uw
    escape_s = -rho+t*h*np.sum(c*ys, axis=0)
    escape_w = t*h*np.sum(c*yw, axis=0)
    orth_s = -c[1]*ys[0]+c[0]*ys[1]
    orth_w = -c[1]*yw[0]+c[0]*yw[1]

    def form(a, b, scale=None):
        g = weight if scale is None else weight*scale
        return np.array([[np.sum(g*abs(a)**2), np.sum(g*np.conj(a)*b)],
                         [np.sum(g*np.conj(b)*a), np.sum(g*abs(b)**2)]])

    heat = 2*load*abs(velocity)**2
    return dict(left=form(us[0], uw[0], heat[0]), right=form(us[1], uw[1], heat[1]),
                escape=form(escape_s, escape_w), orthogonal=form(orth_s, orth_w))


def energies(M, omega_obs, s, w):
    """E = omega_obs * v^dagger M v for v = (s, w); s real, w complex (broadcast)."""
    return omega_obs*(M[0, 0].real*s*s + M[1, 1].real*abs(w)**2 + 2*s*np.real(M[0, 1]*w))


def outcome(el, er):
    """0 none, 1 left only, 2 right only, 3 both. A tie (|E - B| <= 1e-9 B) does not cross."""
    left = el > BARRIER*(1+TIE)
    right = er > BARRIER*(1+TIE)
    return left.astype(int) + 2*right.astype(int)


def phase_fractions(ML, MR, omega_obs, s, r, phases):
    w = r*np.exp(1j*phases)
    o = outcome(energies(ML, omega_obs, s, w), energies(MR, omega_obs, s, w))
    return np.array([np.mean(o == k) for k in range(4)])


def selection_probabilities(ML, MR, omega_obs, s, sigma2, prior, nphase=8192, nradial=2000):
    """Prior probabilities of none / left-only / right-only / both."""
    phases = (np.arange(nphase)+.5)*2*np.pi/nphase
    if prior == "ring":
        return phase_fractions(ML, MR, omega_obs, s, np.sqrt(sigma2), phases)
    if prior == "gaussian":
        u = (np.arange(nradial)+.5)/nradial          # CDF variable: |w|^2 = -sigma2 ln(1 - u)
        r = np.sqrt(-sigma2*np.log1p(-u))
        w = r[:, None]*np.exp(1j*phases)[None, :]
        o = outcome(energies(ML, omega_obs, s, w), energies(MR, omega_obs, s, w))
        return np.array([np.mean(o == k) for k in range(4)])
    raise ValueError(prior)


def least_action(ML, MR, omega_obs, s, rmax, nr=3000, nphase=2048):
    """Smallest hidden-port action |w|^2 giving a left-only or a right-only record."""
    r = np.linspace(0, rmax, nr)
    phases = np.arange(nphase)*2*np.pi/nphase
    w = r[:, None]*np.exp(1j*phases)[None, :]
    o = outcome(energies(ML, omega_obs, s, w), energies(MR, omega_obs, s, w))
    best = {}
    for k, name in ((1, "left"), (2, "right")):
        hit = np.where((o == k).any(axis=1))[0]
        best[name] = float(r[hit[0]]**2) if len(hit) else None
    return best


def admitted_hidden_action(ML, MR, omega_obs, s, sigma2, prior, nphase=8192, nradial=2000):
    """Mean |w|^2 over admitted (single-record) histories, and the fraction of admitted
    records made by an arm whose source-only energy is below the barrier."""
    phases = (np.arange(nphase)+.5)*2*np.pi/nphase
    if prior == "ring":
        r = np.full(1, np.sqrt(sigma2))
    else:
        u = (np.arange(nradial)+.5)/nradial
        r = np.sqrt(-sigma2*np.log1p(-u))
    w = r[:, None]*np.exp(1j*phases)[None, :]
    o = outcome(energies(ML, omega_obs, s, w), energies(MR, omega_obs, s, w))
    single = (o == 1) | (o == 2)
    if not single.any():
        return None, None
    base_l = energies(ML, omega_obs, s, 0j) > BARRIER*(1+TIE)
    base_r = energies(MR, omega_obs, s, 0j) > BARRIER*(1+TIE)
    powered = ((o == 1) & ~base_l) | ((o == 2) & ~base_r)
    return float(np.mean(abs(w[single])**2)), float(np.mean(powered[single]))
