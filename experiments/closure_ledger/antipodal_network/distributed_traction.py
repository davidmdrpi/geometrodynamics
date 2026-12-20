"""Metric traction of the propagated winding-one scalar on a supported handle."""

import json
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import bmat, diags
from scipy.sparse.linalg import spsolve

from . import converter_resonance as scalar
from . import throat_inertia as surface
from .certify_traction import OUT

L = scalar.L
BIASES = (0.0, 0.1, 0.5, 0.9)


def parts(n):
    """Consistent nodal weights. The mixing density jumps to zero at the rim."""
    m, r, k, a = surface.matrices(n)
    h = L / n
    ds = np.full(2 * n + 1, h)
    ds[[0, -1]] *= 0.5
    band = ds.copy()
    band[n] *= 0.5
    band[n + 1 :] = 0
    return m, r, k, a, ds, band


@lru_cache(maxsize=6)
def first(n):
    m, _, k, a = surface.matrices(n)
    _, v = eigh_tridiagonal(
        a / m, -k / np.sqrt(m[1:] * m[:-1]), select="i", select_range=(1, 1)
    )
    return v[:, 0] / np.sqrt(m)


def force_shares(n, v):
    """Mass norm of the projected acceleration. Integrate each rim side separately."""
    m, r, _, _, _, band = parts(n)
    f = band * 2 * r**3 * v
    norm = band @ (4 * r**2 * v**2) - f.sum() ** 2 / m.sum()
    p = r - (m @ r) / m.sum()
    return {
        "first": (f @ first(n)) ** 2 / norm,
        "radius": (f @ p) ** 2 / (norm * (m @ p**2)),
    }


def driven(n, z, e, fixed, project=True, profiles=False):
    """Harmonic response to a unit scalar rim force, rescaled to unit scalar trace."""
    if not (0 <= e < 1 and z > 0):
        raise ValueError("expected positive frequency and stable background")
    m, r, k, a, ds, band = parts(n)
    x = z * z
    count = len(m) - int(fixed)
    mix = z * np.sqrt(2 * e) * band * 2 * r**3

    def tri(d, edges):
        off = -edges[: count - 1]
        return diags([off, d[:count], off], [-1, 0, 1])

    edges = np.full(2 * n, n / L)
    phi = tri(np.r_[0, edges] + np.r_[edges, 0] + ds * (1 - x * r * r), edges)
    bend = tri((1 - e) * a - x * (1 + e) * m, (1 - e) * k)
    cross = diags(mix[:count])
    mat = bmat([[phi, cross], [cross, bend]], format="csc")
    rhs = np.zeros(2 * count)
    rhs[n] = 1
    if project and not fixed:
        constraint = np.r_[np.zeros(count), m]
        u, w = spsolve(mat, np.column_stack([rhs, constraint])).T
        u = u - w * ((constraint @ u) / (constraint @ w))
    else:
        u = spsolve(mat, rhs)
    A = 1 / u[n]
    v, bend = np.split(u * A, 2)
    if fixed:
        v, bend = np.r_[v, 0], np.r_[bend, 0]
    if profiles:
        return v, bend
    kinetic = x * ((ds * r * r) @ (v * v) + (1 + e) * (m @ (bend * bend)))
    strain = edges @ np.diff(v) ** 2 + ds @ v**2 + (1 - e) * (k @ np.diff(bend) ** 2)
    B = kinetic - mix @ (v * bend)
    return {
        "bias": e,
        "waist": "D" if fixed else "N",
        "projected": bool(project and not fixed),
        "A": A,
        "B": B,
        "energy": strain + kinetic,
        "shape_kinetic": x * (1 + e) * (m @ bend**2),
        "force_shares": force_shares(n, v) if e and not fixed else None,
    }


def breathing(z, fixed):
    """Time averaged waist force from a real unit-trace wave, in reduced units."""
    c = 1 / (L * np.tanh(L))

    def rhs(s, y):
        v, p, _ = y
        r = np.sin(1) ** 2 * np.cosh(s)
        shift = np.cosh(s) - c * s * np.sinh(s)
        slope = (1 - c) * np.sinh(s) - c * s * np.cosh(s)
        anisotropy = (p * p - v * v) / r**2
        rate = z * z * v * v
        force = (
            r * np.tanh(s) * slope * (rate + anisotropy)
            + shift * r * (rate - anisotropy)
        ) / 4
        return p, (1 - z * z * r * r) * v, force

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
    v, _, force = sol.y[:, -1]
    return force / v**2


def shooting(z, e, fixed, project=True):
    """Independent continuum solve with a unit scalar flux jump at the rim.

    Columns are initial scalar, initial shift, projection multiplier and load.
    Propagate both fields and their fluxes, plus integrated shift.
    """
    init = np.eye(5, 4)
    init[2:] = 0
    for band in (True, False):

        def rhs(s, y, band=band):
            v, u, p, b, _ = y.reshape(5, 4)
            t = s if band else L - s
            g, w = surface.weights(t, band)
            rho2 = w / g
            cross = 2 * z * np.sqrt(2 * e) * rho2**1.5 if band else 0
            dv = (1 - z * z * rho2) * v + cross * u
            du = cross * v - z * z * (1 + e) * w * u
            du[2] += w
            return np.array([p, b / ((1 - e) * g), dv, du, w * u]).ravel()

        result = solve_ivp(
            rhs, (0, L), init.ravel(), method="DOP853", rtol=3e-12, atol=2e-14
        )
        if not result.success:
            raise RuntimeError(result.message)
        init = result.y[:, -1].reshape(5, 4).copy()
        if band:
            trace = init[0].copy()
            init[2, 3] -= 1
    bc = init[:2] if fixed else init[2:4]
    last = init[4] if project and not fixed else np.array([0, 0, 1, 0])
    mat = np.vstack([bc, last, [0, 0, 0, 1]])
    return 1 / (trace @ np.linalg.solve(mat, [0, 0, 0, 1]))


def continuum(z, e, fixed, project=True):
    a = shooting(z, e, fixed, project)

    def derivative(h):
        hi, lo = [shooting(z * np.sqrt(1 + t), e, fixed, project) for t in (h, -h)]
        return (lo - hi) / (2 * h)

    b = derivative(1e-5)
    finer = derivative(5e-6)
    return {
        "bias": e,
        "waist": "D" if fixed else "N",
        "projected": bool(project and not fixed),
        "A": a,
        "B": (4 * finer - b) / 3,
        "derivative_change": abs(finer - b),
    }


def pulse(n, e=0.5):
    """Retarded response to initial scalar momentum at the rim. No global projection."""
    m, r, k, _, ds, band = parts(n)
    dt = 0.4 * L / n
    mv = ds * r**2
    mu = (1 + e) * m
    mix = np.sqrt(2 * e) * 2 * band * r**3
    v = np.zeros_like(m)
    u = np.zeros_like(m)
    # Centered leapfrog, including the skew velocity term. Both earlier
    # time slices vanish. The unit impulse is a force 1/dt at the first step.
    old_v, old_u = v.copy(), u.copy()
    c = 0.5 * dt * mix
    det = mv * mu + c * c
    trace = []
    for j in range(1, int(1.1 / dt) + 1):
        fv = np.diff(np.diff(v) * n / L, prepend=0, append=0) - ds * v
        fu = (1 - e) * np.diff(np.diff(u) * k, prepend=0, append=0)
        av = dt**2 * fv + 2 * mv * (v - old_v)
        au = dt**2 * fu + 2 * mu * (u - old_u)
        if j == 1:
            av[n] += dt
        new_v = old_v + (mu * av - c * au) / det
        new_u = old_u + (mv * au + c * av) / det
        old_v, v = v, new_v
        old_u, u = u, new_u
        trace.append([v[0], v[-1], u[0], u[-1]])
    trace = np.abs(np.array(trace))

    def arrivals(level):
        times = []
        for column in trace.T:
            hit = np.flatnonzero(column > level)
            times.append(float((hit[0] + 1) * dt) if hit.size else None)
        return times

    return {"n": n, "e": e, "above_1e-5": arrivals(1e-5), "above_1e-3": arrivals(1e-3)}


def run():
    length, _ = scalar.rim_force.calibration()
    rate = scalar.encounter()["rate"]
    z = length * scalar.CARRIER / rate
    grids = []
    for n in (1024, 2048, 4096):
        rows = [driven(n, z, e, f) for e in BIASES for f in (False, True)]
        free = [driven(n, z, e, False, project=False) for e in BIASES[1:]]
        grids.append({"n": n, "internal": rows, "free": free})
    te = np.arcsin(np.tanh(L))
    tw = np.sin(1) ** 2 * np.sinh(L)
    return {
        "z": z,
        "conformal_time_unit": length / rate,
        "unbiased_waist_force_N_D": [breathing(z, f) for f in (False, True)],
        "grids": grids,
        "shooting": [continuum(z, e, f) for e in BIASES for f in (False, True)]
        + [continuum(z, e, False, False) for e in BIASES[1:]],
        "pulse_order": [
            "scalar equator",
            "scalar waist",
            "shift equator",
            "shift waist",
        ],
        "fronts_at_half_bias": [te, tw, te, np.sqrt(3) * tw],
        "pulses": [pulse(n) for n in (256, 512, 1024, 2048)],
    }


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "response.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
