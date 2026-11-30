"""Antipodal refocusing on a closed expanding universe: is the delivered energy redshifted?

A zonal scalar wave on S^d (d = 3: four-dimensional spacetime; d = 4: five) on the
closed background ds^2 = a(eta)^2 (-d eta^2 + dOmega_d^2), with the prescribed scale
factor a(eta) = 1 - cos(eta). That is the closed dust solution in d = 3 and a kinematic
background in d = 4. The field is a test field: no mouths, throats or absorbers.

With phi = a^(-p) chi and p = (d - 1)/2, each zonal harmonic C_n^(p)(cos x) evolves as

    chi_n'' + omega_n(eta)^2 chi_n = 0,
    conformal coupling:  omega_n^2 = n(n + d - 1) + p^2 = (n + p)^2,
    minimal coupling:    omega_n^2 = n(n + d - 1) - (a^p)''/a^p.

Conformal coupling stands in for four-dimensional Maxwell (both are conformally
invariant). Minimal coupling is the non-conformal case, which includes the situation
of a five-dimensional exterior, where Maxwell is not conformally invariant.

Observables, at emission eta_e and at the antipodal refocus eta_e + pi:
* conformal-frame energy  E_hat = sum_n N_n [chi_n'^2 + (n + p)^2 chi_n^2] / 2, and
  E_phys = E_hat / a, which is the comoving-observer energy of a conformal field;
* adiabatic action  J = sum_n N_n [chi_n'^2 + omega_n^2 chi_n^2] / (2 omega_n);
* canonical energy of the minimally coupled field,
  (1/2a) int [(chi' - p H chi)^2 + |grad chi|^2], with H = a'/a;
* the fraction of E_hat within a cap about the pole (emission) or antipode (refocus).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_gegenbauer, gammaln

CAP = 0.8                          # cap radius in radians about the source or its antipode


def scale(eta):
    return 1.0 - np.cos(eta)


def potential(eta, d):
    """(a^p)''/a^p for a = 1 - cos(eta)."""
    p = (d - 1) / 2
    a, a1, a2 = scale(eta), np.sin(eta), np.cos(eta)
    return p * a2 / a + p * (p - 1) * (a1 / a) ** 2


def sphere_area(k):
    """Area of the unit S^k."""
    return 2 * np.pi ** ((k + 1) / 2) / np.exp(gammaln((k + 1) / 2))


def zonal_norm(n, d):
    """N_n = int_{S^d} C_n^(p)(cos x)^2 dOmega."""
    p = (d - 1) / 2
    n = np.asarray(n, dtype=float)
    log = (np.log(np.pi) + (1 - 2 * p) * np.log(2) + gammaln(n + 2 * p)
           - gammaln(n + 1) - np.log(n + p) - 2 * gammaln(p))
    return sphere_area(d - 1) * np.exp(log)


@dataclass
class Packet:
    d: int
    k0: float
    width: float
    nmax: int

    @property
    def p(self):
        return (self.d - 1) / 2

    @property
    def n(self):
        return np.arange(self.nmax + 1)

    def coefficients(self):
        """A packet localized at the pole: smoothed addition-theorem delta, Gaussian in n."""
        n, p = self.n, self.p
        c = (n + p) / p * np.exp(-0.5 * ((n - self.k0) / self.width) ** 2)
        energy = 0.5 * np.sum(zonal_norm(n, self.d) * (n + p) ** 2 * c ** 2)
        return c / np.sqrt(energy)              # unit conformal-frame energy at emission


def omega2(n, eta, d, coupling):
    p = (d - 1) / 2
    base = n * (n + d - 1)
    if coupling == "conformal":
        return base + p ** 2 + 0 * eta
    if coupling == "minimal":
        return base - potential(eta, d)
    raise ValueError(coupling)


def evolve(packet: Packet, eta_e: float, coupling: str, rtol=1e-12, atol=1e-15):
    """Evolve the time-symmetric packet (chi' = 0) from eta_e to eta_e + pi."""
    n, d = packet.n, packet.d
    c = packet.coefficients()
    y0 = np.concatenate([c, np.zeros_like(c)])
    m = len(n)

    def rhs(eta, y):
        return np.concatenate([y[m:], -omega2(n, eta, d, coupling) * y[:m]])

    sol = solve_ivp(rhs, (eta_e, eta_e + np.pi), y0, method="DOP853", rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    return y0, sol.y[:, -1]


def observables(packet: Packet, state, eta, coupling):
    n, d, p = packet.n, packet.d, packet.p
    m = len(n)
    chi, dchi = state[:m], state[m:]
    N = zonal_norm(n, d)
    e_hat = 0.5 * np.sum(N * (dchi ** 2 + (n + p) ** 2 * chi ** 2))
    w2 = omega2(n, eta, d, coupling)
    out = dict(eta=float(eta), a=float(scale(eta)), E_hat=float(e_hat), E_phys=float(e_hat / scale(eta)))
    # The adiabatic quantities need omega_n^2 > 0. Modes without it (n = 0, and n = 1 in
    # d = 4 at early times) are excluded and their conformal-frame energy is reported.
    ok = w2 > 0
    w = np.sqrt(np.where(ok, w2, 1.0))
    per = 0.5 * N * (dchi ** 2 + w2 * chi ** 2)
    excluded = 0.5 * np.sum(np.where(ok, 0.0, N * (dchi ** 2 + (n + p) ** 2 * chi ** 2)))
    out.update(E_ad=float(np.sum(np.where(ok, per, 0.0))), J=float(np.sum(np.where(ok, per / w, 0.0))),
               excluded_fraction=float(excluded / e_hat))
    field = reconstruct(packet, chi, dchi)
    out["cap_pole"], out["cap_antipode"] = cap_fractions(packet, field)
    out["E_hat_grid"] = float(field["total"])
    H = np.sin(eta) / scale(eta)
    x, wgt = field["x"], field["weight"]
    canon = 0.5 * np.trapezoid(((field["dchi"] - p * H * field["chi"]) ** 2 + field["chi_x"] ** 2) * wgt, x)
    out["E_canonical"] = float(canon / scale(eta))
    return out


def reconstruct(packet: Packet, chi_n, dchi_n, points=6001):
    """Field, time derivative and angular derivative on a polar grid, with the energy density."""
    n, d, p = packet.n, packet.d, packet.p
    x = np.linspace(0.0, np.pi, points)
    t = np.cos(x)
    C = np.array([eval_gegenbauer(k, p, t) for k in n])
    dC = np.array([np.zeros_like(t) if k == 0 else -2 * p * np.sin(x) * eval_gegenbauer(k - 1, p + 1, t)
                   for k in n])
    chi, dchi, chi_x = chi_n @ C, dchi_n @ C, chi_n @ dC
    weight = sphere_area(d - 1) * np.sin(x) ** (d - 1)
    density = 0.5 * (dchi ** 2 + chi_x ** 2 + p ** 2 * chi ** 2)
    return dict(x=x, chi=chi, dchi=dchi, chi_x=chi_x, weight=weight, density=density,
                total=np.trapezoid(density * weight, x))


def cap_fractions(packet: Packet, field):
    x, rho = field["x"], field["density"] * field["weight"]
    total = np.trapezoid(rho, x)
    pole = np.trapezoid(np.where(x <= CAP, rho, 0.0), x) / total
    anti = np.trapezoid(np.where(x >= np.pi - CAP, rho, 0.0), x) / total
    return float(pole), float(anti)


def wkb_energy_ratio(packet: Packet, eta_e, eta_a, coupling):
    """Adiabatic prediction for E_ad(eta_a)/E_ad(eta_e) from the emitted spectrum alone."""
    n, d = packet.n, packet.d
    c = packet.coefficients()
    w2e, w2a = omega2(n, eta_e, d, coupling), omega2(n, eta_a, d, coupling)
    ok = (w2e > 0) & (w2a > 0)
    we, wa = np.sqrt(np.where(ok, w2e, 1.0)), np.sqrt(np.where(ok, w2a, 1.0))
    per = np.where(ok, 0.5 * zonal_norm(n, d) * w2e * c ** 2, 0.0)
    return float(np.sum(per * wa / we) / np.sum(per))


def case(d, coupling, eta_e, k0, width, nmax, rtol=1e-12):
    packet = Packet(d, k0, width, nmax)
    start, end = evolve(packet, eta_e, coupling, rtol=rtol)
    emit = observables(packet, start, eta_e, coupling)
    absorb = observables(packet, end, eta_e + np.pi, coupling)
    return dict(d=d, coupling=coupling, eta_e=eta_e, k0=k0, width=width, nmax=nmax,
                emit=emit, absorb=absorb, redshift=emit["a"] / absorb["a"])
