"""Frozen rim response of the Alice handle at the design reflection."""

import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq, root
from scipy.sparse import diags
from scipy.sparse.linalg import eigs

from . import handle_receiver as handle
from . import rim_force
from .certify_converter import OUT
from .passive_converter import CARRIER
from .source_only import RATIO

L = np.arctanh(np.cos(1.0))
ELLIS_RADIUS = 0.00049328


def encounter():
    """Pre-impulse A worldline from the #400 contracting reference."""
    row = handle.orbit(0.802)
    cycle = handle.cycle
    exp = cycle.expansion(row["launch"], row["d"], row["birth"])
    release, reflected, _ = cycle.contracting(
        exp[-1], row["launch"][2], row["d"], handle.wave.K
    )
    eta = reflected.a.t
    p, m = release.a.p, release.a.m
    a = cycle.scale(eta)
    H = cycle.H(eta, p, m)
    return {"eta": eta, "scale": a, "speed": p / H, "rate": a * a * m / H}


def segment(z, band, fixed=False):
    """Shoot from an end to the rim. Both spatial coordinates point inward."""

    def rhs(t, y):
        rho = 1 / np.cosh(t) if band else np.sin(1.0) ** 2 * np.cosh(t)
        return y[1], (1 - (z * rho) ** 2) * y[0], (rho * y[0]) ** 2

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
    return sol.y[:, -1]


def response(z):
    """Stiffness and minus its log squared frequency derivative."""

    def end(values):
        w, v, norm = values
        return np.array([v / w, z**2 * norm / w**2])

    left = end(segment(z, True))
    return np.array([left + end(segment(z, False, fixed)) for fixed in (False, True)]).T


def discrete(z, fixed, panels):
    """Independent forced tridiagonal solve with a unit load at the join."""
    dx = L / panels
    x = dx * np.arange(2 * panels + 1)
    rho = np.where(x <= L, 1 / np.cosh(x), np.sin(1.0) ** 2 * np.cosh(2 * L - x))
    weights = np.full(len(x), dx)
    weights[[0, -1]] *= 0.5
    mass = rho**2 * weights
    diagonal = weights * (2 / dx**2 + 1) - z * z * mass
    if fixed:
        diagonal, mass = diagonal[:-1], mass[:-1]
    ab = np.full((3, len(mass)), -1 / dx)
    ab[1] = diagonal
    load = np.zeros(len(mass))
    load[panels] = 1.0
    field = solve_banded((1, 1), ab, load)
    return 1 / field[panels], z * z * (mass @ field**2) / field[panels] ** 2


def mode(estimate, fixed):
    """Unloaded eigenfrequency and squared trace per unit area norm."""

    def det(z):
        l, r = segment(z, True), segment(z, False, fixed)
        return l[1] * r[0] + l[0] * r[1]

    nu = brentq(det, estimate - 0.05, estimate + 0.05, xtol=1e-12)
    left, right = segment(nu, True), segment(nu, False, fixed)
    trace2 = 1 / (left[2] / left[0] ** 2 + right[2] / right[0] ** 2)
    return nu, trace2


def spectrum(count=20):
    estimates, _ = handle.modes(1.0, panels=2048, count=count)
    rows = []
    for i, estimate in enumerate(estimates):
        nu, w = mode(estimate, bool(i % 2))
        rows.append(
            {
                "waist": "ND"[i % 2],
                "radial": i // 2,
                "nu": nu,
                "trace2": w,
                "static_share": w / nu**2 / rim_force.green().sum(),
            }
        )
    return rows


def summarize(z, lines):
    A, B = response(z)
    G = 1 / A
    G0 = rim_force.green()
    delta = 1 / G0 - A
    beta = max(delta / B)
    if not 0 < beta < 1:
        raise ValueError("no finite one-pole bound in this regime")
    result = {
        "z": z,
        "A": A.tolist(),
        "B": B.tolist(),
        "G": G.tolist(),
        "force_per_unit_strength": (G0 - G).tolist(),
        "delta": delta.tolist(),
        "beta": beta,
        "min_slope": 1 / beta,
        "max_equivalent_ratio": 1 / np.sqrt(1 - beta),
        "equal_clamp_ratio": 1 / np.sqrt(1 - delta.sum() / B.sum())
        if delta.sum() > 0
        else None,
    }
    for label, ratio in (("carrier", 1.0), ("comparison", RATIO)):
        nearest = min(lines, key=lambda line: abs(line["nu"] / z - ratio))
        result[label] = dict(**nearest, ratio=nearest["nu"] / z)
    checks = []
    for n in (1024, 2048, 4096):
        flat = np.array([discrete(z, bc, n) for bc in (False, True)]).T
        nu, u = handle.modes(1.0, panels=n, count=64)
        low = np.sqrt(np.sum(u**2 / nu**4) / np.sum(u**2 / nu**6))
        checks.append(
            {
                "panels": n,
                "A": flat[0].tolist(),
                "B": flat[1].tolist(),
                "moment_ratio": low / z,
                "max_eigenvalue_error": max(
                    abs(nu[i] - r["nu"]) for i, r in enumerate(lines)
                ),
                "max_trace2_error": max(
                    abs(u[i] ** 2 - r["trace2"]) for i, r in enumerate(lines)
                ),
            }
        )
    result["checks"] = checks
    return result


def outgoing(k, angle, extent):
    """Even Jost derivative at the waist, with the outgoing phase factored out."""
    direction = np.exp(1j * angle)
    if not (0 <= angle < np.pi / 2 and (k * direction).imag >= 0):
        raise ValueError("contour must expose the outgoing solution")

    def rhs(t, y):
        v, dv = y
        potential = (1 + (direction * t) ** 2) ** -2
        return direction * dv, direction * (potential * v - 2j * k * dv)

    sol = solve_ivp(
        rhs, (extent, 0.0), [1 + 0j, 0j], method="DOP853", rtol=2e-12, atol=1e-14
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    value, deriv = sol.y[:, -1]
    return value, deriv + 1j * k * value


def ellis_pole(angle, extent):
    def residual(parts):
        _, deriv = outgoing(complex(*parts), angle, extent)
        return [deriv.real, deriv.imag]

    sol = root(residual, [0.72, -0.55], tol=1e-11)
    if not sol.success or np.linalg.norm(sol.fun) > 1e-9:
        raise RuntimeError(sol.message)
    return complex(*sol.x)


def box_pole(angle, extent, panels):
    """Even rotated finite box. Half weight at the waist, zero at far wall."""
    dx = np.exp(1j * angle) * extent / panels
    x = dx * np.arange(panels)
    diagonal = 2 / dx**2 + (1 + x * x) ** -2
    off = np.full(panels - 1, -1 / dx**2)
    off[0] *= np.sqrt(2)
    operator = diags([off, diagonal, off], [-1, 0, 1], format="csc")
    values = eigs(
        operator,
        k=1,
        sigma=(0.68 - 0.62j) ** 2,
        v0=np.exp(-abs(x)),
        return_eigenvectors=False,
        tol=1e-11,
    )
    return np.sqrt(values[0])


def parts(k):
    return [k.real, k.imag]


def ellis(rate):
    points = [(1.12, 30), (1.15, 60), (1.0, 80)]
    roots = [ellis_pole(*pt) for pt in points]
    k = roots[-1]
    checks = [
        {"panels": n, "k": parts(box_pole(1.0, 48.0, n))}
        for n in (2048, 4096, 8192, 16384)
    ]
    return {
        "outgoing": [
            {"angle": a, "extent": r, "k": parts(val)}
            for (a, r), val in zip(points, roots, strict=True)
        ],
        "boxes": checks,
        "ratio": parts(k * rate / (ELLIS_RADIUS * CARRIER)),
        "quality": k.real / (-2 * k.imag),
    }


def run():
    event = encounter()
    length, _ = rim_force.calibration()
    lines = spectrum()
    proper = summarize(length * CARRIER / event["rate"], lines)
    conformal = summarize(length * CARRIER, lines)
    return {
        "event": event,
        "length": length,
        "carrier": CARRIER,
        "comparison": RATIO,
        "required_slope": RATIO**2 / (RATIO**2 - 1),
        "lines": lines,
        "proper": proper,
        "conformal": conformal,
        "ellis": ellis(event["rate"]),
    }


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "response.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
