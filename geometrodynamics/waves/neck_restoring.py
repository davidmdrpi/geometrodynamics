"""Quadratic breathing action in the fixed-mouth family of neck_launch.

All integrals are per unit solid angle. See docs/neck_restoring.md for the
external support assumption and the separate switched-detector calculation.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cholesky, eigh, solve
from scipy.special import dawsn

from .antipodal_complex_structure import _assemble_handle, _segments, handle_geometry
from .neck_launch import mouth_shell

XI = 3 / 16


def pulse_multiplier(omega, coupling, duration):
    """Ratio of retarded to static impulse for one Gaussian and a frozen detector."""
    w, h = np.asarray(omega, float), np.asarray(coupling, float)
    if (w.ndim != 1 or w.shape != h.shape or not np.all(np.isfinite(w) & (w > 0))
            or not np.isfinite(h).all() or not np.any(h)
            or not math.isfinite(duration) or duration <= 0):
        raise ValueError("need positive frequencies and duration and a nonzero coupling vector")
    z = w * duration
    weights = (h / w) ** 2
    return float(weights @ (2 * z * dawsn(z)) / weights.sum())


def direct_terms(a, step=1e-4):
    """Fixed-background potential Hessian and kinetic terms for unit flux."""
    b, length = handle_geometry(a)
    radius = math.sin(a)
    t, weights = np.polynomial.legendre.leggauss(96)
    top = math.asinh(length / b)
    z = (t + 1) * top / 2
    # s = b sinh(z), ds = r dz. Fold both halves into the weights.
    dz = weights * top
    r = b * np.cosh(z)
    x = b * np.sinh(z) / length
    phi = np.tanh(z) / b ** 2
    endpoint = math.cos(a) / b ** 2
    u = -b / length ** 2
    v = b * (1 - x ** 2) / r ** 2
    volume = dz * r ** 4
    inertia = XI * (volume @ (6 * v * (u + v) * phi ** 2))
    deficit = 0.75 * XI * (volume @ ((u - v) ** 2 * phi ** 2))

    # Relative second derivative of r^3/S at fixed x, plus the two junctions.
    ratio2 = (3 * (1 - x ** 2) / r ** 2 + 3 * v ** 2 - 6 * u * v
              + 1 / length ** 2 + 3 * u ** 2)
    stiffness = 0.5 * (dz @ (ratio2 / r ** 2)) - 9 / 8 * radius ** 3 / length ** 3 * endpoint ** 2

    def potential(q):
        half = math.sqrt(radius ** 2 - (b + q) ** 2)
        changed = np.hypot(b + q, half * x)
        gradient = 0.5 * (dz @ ((changed / r) ** 3 / r ** 2)) * length / half
        shell = 9 / 8 * radius ** 2 * (math.cos(a) - half / radius)
        return gradient - shell * endpoint ** 2

    dq = step * b
    fd = (potential(dq) - 2 * potential(0) + potential(-dq)) / dq ** 2
    return dict(C=float(stiffness), C_fd=float(fd), M=float(inertia), L=float(deficit))


def static_pull(a):
    """Continuum hᵀ K⁻¹ h from the exterior impedance and neck first integral."""
    b, length = handle_geometry(a)

    def exterior(chi, y):
        weight = math.sin(chi) ** 3
        return y[1] / weight, 2.25 * weight * y[0]

    sol = solve_ivp(exterior, (math.pi / 2, a), [0., -1.],
                    method="DOP853", rtol=1e-12, atol=1e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    impedance = -sol.y[1, -1] / sol.y[0, -1]
    # y = s/r, ds/r^3 = dy/b^2. F is quadratic in y.
    nodes, weights = np.polynomial.legendre.leggauss(4)
    y = (nodes + 1) * math.cos(a) / 2
    dmu = weights * math.cos(a) / (2 * b ** 2)
    force = 3 * ((1 - y ** 2) / b - b * y ** 2 / length ** 2) + b / length ** 2
    load = mouth_shell(a) * math.cos(a) / b ** 2 - force
    trace = (dmu @ load) / (1 + impedance * dmu.sum())
    return float(2 * (dmu @ (load - impedance * trace) ** 2 + impedance * trace ** 2))


def field_blocks(a, refine=1, order=12):
    """Odd field stiffness, mass, q-force and velocity cross term on the full circle."""
    b, length = handle_geometry(a)
    scale = 4 / b
    radius = math.sin(a)

    def force(s):
        # Integrate the gradient coupling by parts, retaining its boundary term below.
        r2 = s ** 2 + b ** 2
        return -6 * b * s * radius ** 2 / (length ** 2 * r2 ** 3.5)

    def cross(s):
        r2 = s ** 2 + b ** 2
        phi = s / (b ** 2 * np.sqrt(r2))
        expansion = -b / length ** 2 + 3 * b * (1 - (s / length) ** 2) / r2
        return 2 * XI * expansion * phi

    args = (a, 0, scale, False, refine, order)
    k, m, h = _assemble_handle(*args, profile=force, region=0)[:3]
    c = _assemble_handle(*args, profile=cross, region=0)[2]
    mouth = (len(_segments(a, False, scale, refine)[0][0]) - 1) * order
    h[mouth] += mouth_shell(a) * math.cos(a) / b ** 2 - b / length ** 2
    return (2 * k[1:-1, 1:-1], 2 * m[1:-1, 1:-1], 2 * h[1:-1], 2 * c[1:-1])


def radius_probe(a, refine=1):
    """Solve the dynamical pencil and check a specified pole by inverse design."""
    terms = direct_terms(a)
    stiffness, mass, loss = terms["C"], terms["M"], terms["L"]
    k, m, h, c = field_blocks(a, refine)
    pull = h @ solve(k, h, assume_a="pos")
    residual = mass - c @ solve(m, c, assume_a="pos")
    target = 0.5
    lam = target ** 2
    drive = h + lam * c
    required = (stiffness - drive @ solve(k - lam * m, drive, assume_a="pos")) / lam - mass
    full_k = np.block([[k, -h[:, None]], [-h[None, :], np.array([[stiffness]])]])

    def modes(extra, count):
        full_m = np.block([[m, c[:, None]], [c[None, :], np.array([[mass + extra]])]])
        cholesky(full_m)
        # Solve in reciprocal eigenvalues. eigh also checks stiffness positivity.
        vals, vecs = eigh(full_m, full_k, subset_by_index=[len(k) + 1 - count, len(k)])
        # Eigenvectors have unit stiffness norm and mass norm squared vals.
        fractions = (residual + extra) * vecs[-1] ** 2 / vals
        return (1 / np.sqrt(vals[::-1])).tolist(), fractions[::-1].tolist()

    frequencies, fractions = modes(2 * loss, 5)
    check, _ = modes(required, 1)
    return dict(terms, P=float(pull), P_static=static_pull(a), C_over_P=float(stiffness / pull),
                residual_over_L=float(residual / loss), required_over_L=float(required / loss),
                target_check=check[0], frequencies=frequencies, fractions=fractions,
                first_five=sum(fractions))


def radius_spectrum(a, extra_over_loss=2.0, refine=1):
    """Every mode of the pencil: frequencies, radius fractions and the free field.

    Added after review. ``free`` is the lowest odd field mode with the radius
    held fixed. It shows which part of a frequency match is due to the field.
    """
    terms = direct_terms(a)
    k, m, h, c = field_blocks(a, refine)
    extra = extra_over_loss * terms["L"]
    full_k = np.block([[k, -h[:, None]], [-h[None, :], np.array([[terms["C"]]])]])
    full_m = np.block([[m, c[:, None]], [c[None, :], np.array([[terms["M"] + extra]])]])
    weight = terms["M"] - c @ solve(m, c, assume_a="pos") + extra
    lam, vecs = eigh(full_k, full_m)
    free = eigh(k, m, eigvals_only=True, subset_by_index=[0, 0])[0]
    return np.sqrt(lam), weight * vecs[-1] ** 2, float(math.sqrt(free))


def neck_acceleration(radius, speed, pressure):
    """Proper acceleration of the areal radius at the centre of a symmetric neck.

    ``pressure`` is 8 pi G_5 times the total radial pressure there. This is the
    radial Einstein equation at a point where the areal radius is extremal along
    the neck. Lapse, radial metric and matter are otherwise arbitrary.
    """
    if not radius > 0:
        raise ValueError("radius must be positive")
    return -(1 + speed ** 2) / radius - pressure * radius / 3


def center_frequency_squared(b, response):
    """Proper-time frequency squared of a static neck with tension B^-response.

    The response is taken as instantaneous.
    """
    if not b > 0:
        raise ValueError("neck radius must be positive")
    return (response - 2) / b ** 2


def required_response(b, frequency, lapse=1.0):
    """Exponent the total radial tension must follow at a given pole.

    ``frequency`` is measured on the global clock and ``lapse`` is the static
    lapse at the centre, so the proper-time frequency there is their ratio.
    """
    if not b > 0 or not lapse > 0:
        raise ValueError("neck radius and lapse must be positive")
    return 2 + (frequency * b / lapse) ** 2


def mouth_slope_rate(a, constrained):
    """Rate of the proper slope rho'/Lambda at the mouth per unit dq/dt.

    This is w' - alpha rho' for the motions of ``einstein_kinetic``. Zero means
    that the angular extrinsic curvature of the mouth is kept to first order.
    """
    b, length = handle_geometry(a)
    radius = math.hypot(length, b)
    velocity_slope = -2 * b / (length * radius)
    alpha = (-2 if constrained else -1) * b / length ** 2
    return velocity_slope - alpha * length / radius


def einstein_kinetic(a, constrained):
    """Integral of K_ij K^ij - K^2 over the neck per unit solid angle and dq/dt^2.

    The areal velocity is that of the registered family, b(1-x^2)/r. If
    ``constrained`` the radial strain rate obeys the momentum constraint with
    no matter momentum, alpha = w'/r'. Otherwise it is the family's -b/S^2.
    """
    b, length = handle_geometry(a)
    top = math.asinh(length / b)
    t, weights = np.polynomial.legendre.leggauss(96)
    z = (t + 1) * top / 2
    s, r = b * np.sinh(z), b * np.cosh(z)
    ds = weights * top * r
    w = b * (1 - (s / length) ** 2) / r
    if constrained:
        # w'/r' with r' = s/r. The factor s cancels.
        alpha = -b * (2 / length ** 2 + (1 - (s / length) ** 2) / r ** 2)
    else:
        alpha = -b / length ** 2
    v = w / r
    return float(ds @ (-6 * v * (v + alpha) * r ** 3))
