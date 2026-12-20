"""Transverse throat inertia on the supported, circular Alice profile."""

import json

import numpy as np
from scipy.integrate import quad, solve_ivp, trapezoid
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import brentq

from . import converter_resonance as scalar
from .reciprocal_storage import I

L = scalar.L
OUT = scalar.OUT.parent / "20261219_throat_inertia"


def breathing(length):
    """Fixed-rim cosh family of neck_collapse_protocol, per unit tension."""
    waist = length * np.sin(1) ** 2
    c = 1 / (L * np.tanh(L))

    def displacement(s):
        return np.cosh(s) - c * s * np.sinh(s)

    def jacobi(s):
        normal = 1 - c * s * np.tanh(s)
        derivative = -c * (np.tanh(s) + s / np.cosh(s) ** 2)
        return derivative**2 - 2 * (normal / np.cosh(s)) ** 2

    mass = 4 * np.pi * waist**2 * quad(lambda s: displacement(s) ** 2, 0, L)[0]
    stiffness = 4 * np.pi * quad(jacobi, 0, L)[0]
    return {
        "waist": waist,
        "mass_per_tension": mass,
        "stiffness_per_tension": stiffness,
        "trial_proper_frequency": np.sqrt(stiffness / mass),
    }


def weights(s, band):
    """Stiffness and inertia densities for shifts of a circular section."""
    g = np.cosh(s) ** -2
    return g, g**2 if band else np.sin(1.0) ** 4


def moments():
    """Weight of the rigid shift and the two translation-free static stiffnesses."""

    def cumulative(s, band):
        u = np.tanh(s)
        return u - u**3 / 3 if band else s * np.sin(1.0) ** 4

    total = sum(cumulative(L, band) for band in (True, False))

    def integrand(s):
        return sum(cumulative(s, band) ** 2 for band in (True, False)) * np.cosh(s) ** 2

    cn = quad(integrand, 0, L)[0] / total**2
    cd = quad(lambda s: np.cosh(s) ** 2, 0, L)[0]
    return total, np.array([1 / cn, 1 / cd])


def segment(x, band, fixed=False):
    """Shift, inward flux and integrated kinetic weight from one end to the rim."""

    def rhs(s, y):
        g, w = weights(s, band)
        return y[1] / g, -x * w * y[0], w * y[0] ** 2

    sol = solve_ivp(
        rhs,
        (0, L),
        (int(not fixed), int(fixed), 0.0),
        method="DOP853",
        rtol=2e-12,
        atol=1e-14,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    shift, flux, norm = sol.y[:, -1]
    return np.array([flux / shift, x * norm / shift**2])


def response(x):
    """A and -x dA/dx for N and D, away from poles and zero traces."""
    if x <= 0:
        raise ValueError("use moments for the static problem")
    band = segment(x, True)
    (an, ad), (bn, bd) = np.array(
        [band + segment(x, False, fixed) for fixed in (False, True)]
    ).T
    rigid = 1 / (x * moments()[0])
    gn = 1 / an + rigid
    return np.array([[1 / gn, ad], [(bn / an**2 - rigid) / gn**2, bd]])


def matrices(panels):
    """Lumped mass, nodal radius, edge stiffness and stiffness diagonal."""
    h = L / panels
    s = h * np.arange(panels + 1)
    mass = np.r_[weights(s, True)[1], np.full(panels, weights(L, False)[1])] * h
    mass[[0, -1]] *= 0.5
    k = weights(s[:-1] + h / 2, True)[0] / h
    k = np.r_[k, k[::-1]]
    radius = np.r_[1 / np.cosh(s), np.sin(1) ** 2 * np.cosh(s[-2::-1])]
    return mass, radius, k, np.r_[k, 0] + np.r_[0, k]


def mesh(x, panels, fixed):
    """Unit rim load on a lumped mesh. Balance the N load before solving."""
    mass, _, k, base = matrices(panels)
    diag = base - x * mass
    force = np.zeros_like(mass)
    force[panels] = 1
    if not fixed:
        force -= mass / mass.sum()
    # At zero frequency pin the null vector temporarily, then remove its mean.
    if fixed or x == 0:
        diag, force, k = diag[:-1], force[:-1], k[:-1]
    u = solve_banded((1, 1), np.array([np.r_[0, -k], diag, np.r_[-k, 0]]), force)
    if len(u) < len(mass):
        u = np.r_[u, 0]
    if not fixed:
        u -= (mass @ u) / mass.sum()
    return 1 / u[panels], x * (mass @ u**2) / u[panels] ** 2


def distributed(panels, x, slope, b, length, rate):
    """Exploratory inverse design. Fit a spring density and the tension times gain²."""
    m, radius, k, diagonal = matrices(panels)
    profile = radius - (m @ radius) / m.sum()
    moments = m * profile

    def solve(y, coupling):
        a = diagonal + (coupling - x * y) * m
        shift = solve_banded(
            (1, 1), np.array([np.r_[0, -k], a, np.r_[-k, 0]]), coupling * moments
        )
        load = coupling * (moments @ (profile - shift))
        kinetic = x * (m @ shift**2)
        return load, kinetic, shift

    def residual(coupling):
        f, t, _ = solve(1, coupling)
        return t + slope * f

    coupling = brentq(residual, 2 * x, 100 * x)
    f, t, shift = solve(1, coupling)
    if f >= 0:
        raise ArithmeticError("no positive normalization")
    gain = -b / f
    sigma_gain2 = gain * I / (np.pi * rate * length**2)
    nu2, vectors = eigh_tridiagonal(
        diagonal / m, -k / np.sqrt(m[:-1] * m[1:]), select="i", select_range=(1, 1)
    )
    overlap = (vectors[:, 0] @ (np.sqrt(m) * profile)) ** 2 / (moments @ profile)

    def compare(y):
        r2 = scalar.RATIO**2
        result = solve(y, coupling)[0] / (-f)
        target = (r2 - 1) * y / (y - r2)
        return {
            "y": y,
            "load_over_b": result,
            "target_over_b": target,
            "difference_over_b": result - target,
        }

    inertia_scale = 2 * np.pi * length**4
    area = 4 * np.pi * length**2 * trapezoid(radius**2, dx=L / panels)
    return {
        "panels": panels,
        "coupling": coupling,
        "gain": gain,
        "tension_times_fractional_gain_squared": sigma_gain2,
        "rest_energy_times_fractional_gain_squared": area * sigma_gain2,
        "locked_mass_per_tension_gain_squared": inertia_scale * (moments @ profile),
        "carrier_mass_per_tension_gain_squared": inertia_scale * (m @ shift**2),
        "speed_per_unit_gain_and_drive": np.sqrt(x) * max(abs(shift)),
        "first_internal_eigenvalue": nu2[0],
        "first_weight": overlap,
        "first_pole_ratio": np.sqrt((coupling + nu2[0]) / x),
        "slope": t / (-f),
        "mean_residual": abs(m @ shift),
        "samples": [compare(y) for y in (0, 0.98, 1, 1.02, 4, 9)],
    }


def run():
    length, _ = scalar.rim_force.calibration()
    rate = scalar.encounter()["rate"]
    omega = scalar.CARRIER
    x = (omega * length / rate) ** 2
    b = -np.linalg.eigvalsh(scalar.handle.balanced().reflector())[0]
    slope = scalar.RATIO**2 / (scalar.RATIO**2 - 1)
    total, static = moments()
    a, kinetic = response(x)
    efficiency = (static - a) / kinetic
    other_a, other_b = scalar.response(np.sqrt(x))
    other = (scalar.response(0)[0] - other_a) / other_b
    beta = max(*efficiency, *other)
    errors = []
    for n in [1024, 2048, 4096]:
        a0 = np.array([mesh(0, n, f)[0] for f in (False, True)])
        am, bm = np.array([mesh(x, n, f) for f in (False, True)]).T
        errors.append(
            {
                "panels": n,
                "static": max(abs(static - a0)),
                "A": max(abs(a - am)),
                "B": max(abs(kinetic - bm)),
            }
        )
    h = 1e-6
    diff = (response(x * (1 - h))[0] - response(x * (1 + h))[0]) / (2 * h)
    return {
        "length": length,
        "rate": rate,
        "omega": omega,
        "x": x,
        "action": I,
        "b": b,
        "required_slope": slope,
        "target_follower_mass": 2 * I * b / (omega**2 * slope),
        "breathing": breathing(length),
        "rigid_weight": total,
        "rigid_mass_per_tension": 2 * np.pi * length**2 * total,
        "order": ["N projected", "D"],
        "static": static.tolist(),
        "A": a.tolist(),
        "B": kinetic.tolist(),
        "mass_per_tension": (2 * np.pi * length**2 * kinetic / x).tolist(),
        "delta_over_B": efficiency.tolist(),
        "scalar_delta_over_B": other.tolist(),
        "min_slope": 1 / beta,
        "remaining_T_over_b": (1 - beta * slope) / (1 - beta),
        "max_B_difference": max(abs(diff - kinetic)),
        "mesh_errors": errors,
        "exploratory_distributed": [
            distributed(n, x, slope, b, length, rate) for n in (1024, 2048, 4096)
        ],
    }


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "response.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
