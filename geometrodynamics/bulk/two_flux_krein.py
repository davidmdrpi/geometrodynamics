"""Canonical energy and internal resonance on the two-flux branch. See docs/two_flux_krein.md."""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from . import closed_shapes as cs
from . import two_flux_space as tf


def _part():
    part, = (p for p in cs.sector(0, 0) if p["size"] > 3)
    return part


def slow_pair(values):
    """Two slow roots plus two permanent zeros. Keep the zeros in symmetric sums near a crossing."""
    group = values[np.abs(values) < 0.5]
    if len(group) != 4 or not np.isfinite(values).all():
        raise ValueError("slow cluster not isolated")
    _, b, c, d = sorted(group, key=abs)
    if abs(b) > 1e-6:
        raise ValueError("zero modes not resolved")
    trace = group.sum()
    det = (trace**2 - np.sum(group**2)) / 2
    return (c, d), trace.real, det.real


def window(b, points, gauge):
    """Find the collision, the static zero and the 2:1 resonance. No threshold on growth."""
    @lru_cache(None)
    def sample(Q):
        v = cs.modes(_part(), tf.static_space(b, Q), 0, 1, points=points, gauge=gauge)
        return slow_pair(v)

    def root(fraction, lo, hi):
        def equation(Q):
            _, trace, det = sample(Q)
            return det - fraction * trace**2

        return brentq(equation, lo, hi, xtol=3e-10)

    left = root(0.25, 0.52, 0.61)
    right = root(0, 0.52, 0.61)
    resonance = root(4 / 25, left, right)
    width = right - left
    below = sample(left - width / 2)[0]
    above = sample(right + width / 2)[0]
    return dict(left=left, right=right, resonance=resonance, trace=sample(resonance)[1],
                below=[list(map(float, (z.real, z.imag))) for z in below],
                above=[list(map(float, (z.real, z.imag))) for z in above])


def _profiles(space, points, gauge, ell):
    """Real mode shapes per unit log W at the equator. Include both endpoints for boundary terms."""
    part = _part()
    vals, coeff = cs.modes(part, space, 0, 1, points=points, gauge=gauge, coefficients=True)
    pair = slow_pair(vals)[0]
    if any(z.real >= 0 or abs(z.imag) >= 0.01 * abs(z.real) for z in pair):
        raise ValueError("two distinct oscillations required")
    ix = [np.argmin(abs(vals - z)) for z in pair]
    b = space["b"]
    top = np.arcsinh(space["end"] / b)
    y = np.r_[0, np.arcsinh(ell / b), top]
    basis = {p: cs._functions(y, top, b, p, points) for p in set(abs(part["weight"]))}
    out = []
    for order in (0, 1):
        mats = np.stack([basis[abs(p)][order] for p in part["weight"]])
        components = np.einsum("cij,cjk,lc->lki", mats, coeff[:, :, ix], part["basis"], optimize=True)
        h = np.einsum("pab,pki->abki", cs.TENSORS, components[:36])
        # Time-odd components in cs are divided by i q. Convert from the rotated time frame.
        out.append(np.stack([h[0, 0]/2, h[2, 2]/2, h[1, 1]/2, h[3, 3]/2, h[0, 2],
                             components[42], components[37]]))
    profiles = np.stack(out) / out[0][2, :, -1][None, None, :, None]
    return np.array(pair), profiles.real, float(np.max(abs(profiles[0].imag)))


def kinetic_form(y, weights):
    """Gram matrix of the ADM kinetic form with scalar and electric terms."""
    d, w, r, scalar, electric = y
    trace = d + w + 3 * r

    def gram(x):
        return (x * weights) @ x.T

    return gram(d) + gram(w) + 3*gram(r) - gram(trace) + gram(scalar) + gram(electric)


def _mass(g, y, slopes, u, du, weights):
    f = np.sqrt(g["wound"])
    velocities = np.array([y[1]-du, y[2]-u*slopes[1], y[3]-u*slopes[2],
                           y[5]-u*f*g["dchi"], y[6]-u*g["B"]])
    return kinetic_form(velocities, weights*g["W"]*g["R"]**3/g["N"])


def radial_data(space, points, gauge, order=160):
    """Background quadrature and linear displacements, including the radial shift per unit velocity."""
    x, weights = np.polynomial.legendre.leggauss(order)
    ell = (1 + x) * (space["end"] / 2)
    g = tf.fields(space, ell)
    roots, profiles, leakage = _profiles(space, points, gauge, ell)
    y, dy = profiles[:, :, :, 1:-1]
    N = g["N"]
    u = N*y[4]
    du = N*dy[4] + g["dN"]*y[4]
    slopes = np.array([g["dN"]/N, g["dW"]/g["W"], g["dR"]/g["R"]])
    weights *= space["end"] / 2
    mass = _mass(g, y, slopes, u, du, weights)
    return dict(ell=ell, roots=roots, leakage=leakage, g=g, weights=weights, profiles=profiles, slopes=slopes,
                u=u, du=du, mass=mass, omega=np.sqrt(-roots.real), tip=space["lapse"]*space["b"]**3)


def action(data, displacement, velocity):
    """Twice the half-space ADM Lagrangian, per unit angular volume, continued analytically.

    The independent perturbations are log lapse, log radial scale, log W, log R, radial shift,
    sqrt(F) times chi and A_theta. Only the shift uses the velocity in place of the displacement.
    """
    g, slopes = data["g"], data["slopes"]
    shape, derivative = data["profiles"][:, :, :, 1:-1]
    y = np.einsum("amx,m->ax", shape, displacement)
    dy = np.einsum("amx,m->ax", derivative, displacement)
    dt = np.einsum("amx,m->ax", shape, velocity)
    beta, dbeta = velocity @ data["u"], velocity @ data["du"]
    N, D = g["N"]*np.exp(y[0]), np.exp(y[1])
    W, R = g["W"]*np.exp(y[2]), g["R"]*np.exp(y[3])
    n, w, r = slopes + dy[[0, 2, 3]]
    f = np.sqrt(g["wound"])
    X = f*g["dchi"] + dy[5]
    Y = g["B"] + dy[6] + slopes[1]*y[6]  # A_theta' divided by unperturbed W
    kd = dt[1] - dbeta - beta*dy[1]
    kw = dt[2] - beta*w
    kr = dt[3] - beta*r
    kinetic = (kd**2 + kw**2 + 3*kr**2 - (kd + kw + 3*kr)**2
               + (dt[5] - beta*X)**2 + np.exp(-2*y[2])*(dt[6] - beta*Y)**2)
    spatial = (6*r*(w+r) + 2*n*(w+3*r) - X**2 - np.exp(-2*y[2])*Y**2)/D**2
    # tf.fields stores sqrt(2) times the physical three-form amplitude (see tf.checks).
    spatial += ((6 - 3*f**2*np.sin(g["chi"] + y[5]/f)**2)/R**2
                - 2*g["Lambda"] - 0.5*g["H"]**2*np.exp(-6*y[3]))
    # The integrated spatial curvature contributes at the regular axis where W'/D = 1.
    tip = data["profiles"][0, :, :, 0] @ displacement
    return (data["weights"] @ (N*D*W*R**3*(kinetic/N**2 + spatial))
            + 2*data["tip"]*np.exp(tip[0] + 3*tip[3]))


def coefficient(data, x, v, degree, radius=0.04, samples=16):
    """Taylor coefficient by a small complex circle. Avoid third differences at real step size."""
    roots = radius*np.exp(2j*np.pi*np.arange(samples)/samples)
    return np.mean([action(data, z*x, z*v)/z**degree for z in roots])


def nonlinear(data, radius=0.04):
    """Quadratic on-shell check and coefficient of the slow-slow-fast-conjugate monomial."""
    omega, mass = data["omega"], data["mass"]
    static = np.array([coefficient(data, e, np.zeros(2), 2, radius).real for e in np.eye(2)])
    defect = static / (omega**2 * np.diag(mass)) + 1

    def cubic(slow, fast):
        x = np.array([slow, fast])
        return coefficient(data, x, 1j*omega*x*[1, -1], 3, radius)

    mixed = (cubic(1, 1) - cubic(1, -1))/2 - cubic(0, 1)
    return defect, mixed


def reslice(data, strength=0.3):
    """Add a linearized time diffeomorphism tau(ell) times each mode velocity.

    tau' vanishes at both ends. At fixed time only lapse and radial shift change.
    """
    g, profiles = data["g"], data["profiles"].copy()
    N = g["N"]
    wave = np.pi / data["weights"].sum()
    tau = strength * np.cos(wave * data["ell"])
    dtau = -strength * wave * np.sin(wave * data["ell"])
    profiles[0, 0] -= data["omega"][:, None]**2 * np.r_[strength, tau, -strength]
    profiles[1, 0, :, 1:-1] -= data["omega"][:, None]**2 * dtau
    u = data["u"] - N**2 * dtau
    du = data["du"] - 2*N*g["dN"]*dtau + N**2 * wave**2 * tau
    y = profiles[0, :, :, 1:-1]
    slopes = data["slopes"]
    mass = _mass(g, y, slopes, u, du, data["weights"])
    return dict(data, profiles=profiles, u=u, du=du, mass=mass)


def resonant_rates(mass, omega, mixed):
    """In the ideal resonant limit, dA/dt = -i g1 A*B and dB/dt = i g2 A²."""
    slow, fast = np.diag(mass)
    w = omega[0]
    if slow * fast >= 0 or w <= 0 or abs(omega[1]/w - 2) > 0.02:
        raise ValueError("need an opposite-sign pair near 2:1")
    return mixed/(2*slow*w), -mixed/(8*fast*w)


def envelope_control(g1, g2, amplitude=1e-7):
    """Integrate both phase choices to half the formal growth time in the cubic normal form only."""
    from scipy.integrate import solve_ivp

    if not (g1*g2 > 0 and amplitude > 0):
        raise ValueError("need a coupled opposite-energy resonance")
    rate = np.sqrt(g1*g2)
    eta = rate/g1

    def rhs(_, state):
        a, b = state
        return [-1j*g1*a.conjugate()*b, 1j*g2*a**2]

    end = 0.5/(rate*amplitude)
    gains = []
    balance = []
    for sign in (1, -1):
        solution = solve_ivp(rhs, (0, end), [amplitude+0j, sign*1j*eta*amplitude],
                             method="DOP853", rtol=1e-11, atol=1e-13*amplitude)
        if not solution.success:
            raise RuntimeError(solution.message)
        a, b = solution.y / amplitude
        gains.append(float(abs(a[-1])))
        balance.append(float(np.max(abs(abs(a)**2 - abs(b/eta)**2))))
    return dict(amplitude=amplitude, duration=float(end), gains=gains, relative_balance_error=max(balance))
