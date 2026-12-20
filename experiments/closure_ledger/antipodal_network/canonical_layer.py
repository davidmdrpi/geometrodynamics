"""Reconstruct the sharpest angular layers at fixed projected positions and momenta."""

import ctypes as ct
import itertools
import json

import numpy as np
from scipy.fft import dct
from scipy.optimize import brentq, least_squares

from . import canonical_neck as cn


def snapshot(n, fixed, count):
    fn = cn.library().snapshot
    fn.argtypes = (
        [ct.c_int] * 2 + [ct.c_double] * 2 + [ct.c_int] * 2 + [ct.c_void_p] * 2
    )
    state = np.zeros((n + 1, 3, 10))
    rows = np.zeros((count, len(cn.FIELDS)))
    code = fn(
        n,
        fixed,
        cn.q.waist.carrier(),
        cn.q.amplitude(fixed, 1),
        count,
        int(np.ceil(n / 18)),
        rows.ctypes.data,
        state.ctypes.data,
    )
    if code:
        raise RuntimeError(f"snapshot stopped with status {code}")
    return state, rows[-1]


def extract(n, fixed, state, row):
    i = round(row[13] * n)
    if row[14] != 0 or row[26] != 160 or i == n or (fixed and i == 0):
        raise ValueError(
            "expected an unconstrained axial node with a peak at zero angle"
        )
    center = state[i]
    slopes = np.diff(state[max(0, i - 1) : i + 2, 0], axis=0) / (cn.q.waist.H / n)
    return {
        "n": n,
        "sector": "D" if fixed else "N",
        "time": row[0],
        "node": i,
        "work": row[6],
        "state": center.tolist(),
        "slopes": slopes.tolist(),
    }


def geometry(phi, pos, sides):
    winding = np.r_[np.arange(0, 10, 2), np.arange(1, 10, 2)][:, None]
    f = np.cos(winding * phi)
    df = -winding * np.sin(winding * phi)
    r = pos[:5] @ f[:5]
    c, e = pos[:5] @ df[:5], pos[5:] @ df[5:]
    a, b = sides[:, :5] @ f[:5], sides[:, 5:] @ f[5:]
    # Multiply the metric coefficients by r^2 to get finite Fourier series.
    A = r * r * (1 + a * a) + c * c
    B = r * r * (1 + b * b) + e * e
    C = r * r * a * b + c * e
    D = r * r * (1 + a * a + b * b) + c * c + e * e + (a * e - b * c) ** 2
    return f, A, B, C, D


def kinetic(v, geo):
    f, A, B, C, _ = geo
    u, w = v[:5] @ f[:5], v[5:] @ f[5:]
    return u * (B * u - C * w) + w * (A * w - C * u)


def rule(order, extent):
    # Integrate in t = log(2 phi / pi) with short panels near the outer end.
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.r_[np.arange(-extent, -4), np.arange(-4, 0.01, 0.125)]
    h = np.diff(edges)[:, None] / 2
    phi = np.pi / 2 * np.exp(edges[:-1, None] + h * (x + 1))
    return phi.ravel(), (phi * h * w).ravel()


def reconstruct(record, order=16, extent=300, degree=32):
    pos, p, v = np.array(record["state"])
    sides = np.array(record["slopes"])
    dz = cn.q.waist.H / record["n"]
    base = geometry(np.arange(degree + 1) * np.pi / (2 * degree), pos, sides)
    den = base[-1][:, 0]
    slack = 1 - kinetic(v, base)[:, 0] / den
    side = slack.argmin()
    j = abs(v).argmax()
    # Fix the largest component of the direction. Replace its coordinate
    # with the log of Q/D at the active endpoint, then rescale the vector.
    x = v.copy()
    x[j] = np.log(slack[side])
    phi, weights = rule(order, extent)
    weights *= 2 * dz / np.pi
    geo = geometry(phi, pos, sides)
    diff = -2 * np.sin(np.arange(degree + 1)[:, None] * phi) ** 2

    def integrals(vel, g, rad, wt):
        f, A, B, C, D = g
        u, w = vel[:5] @ f[:5], vel[5:] @ f[5:]
        weight = wt / np.sqrt(rad)
        mom = np.r_[
            f[:5] @ ((B * u - C * w) * weight).sum(axis=0),
            f[5:] @ ((A * w - C * u) * weight).sum(axis=0),
        ]
        energy = np.sum(D * weight - np.sqrt(A) * wt)
        return mom, energy

    def evaluate(y):
        vel = y.copy()
        vel[j] = v[j]
        vel *= np.sqrt((1 - np.exp(y[j])) * den[side] / kinetic(vel, base)[side, 0])
        values = base[-1] - kinetic(vel, base)
        coeff = dct(values, type=1, axis=1) / degree
        coeff[:, [0, -1]] *= 0.5
        # Evaluate R(phi)-R(0) using cos(2m phi)-1, so that the independently
        # represented gap survives even below machine epsilon.
        axis = values[:, 0].copy()
        axis[side] = den[side] * np.exp(y[j])
        rad = axis[:, None] + coeff @ diff
        if min(axis) <= 0 or rad.min() <= 0:
            raise ValueError("additional angular constraint encountered")
        mom, energy = integrals(vel, geo, rad, weights)
        return (mom - p) / dz, energy, vel

    # Check the unmodified state with exactly the original quadrature.
    grid = geometry(np.arange(161) * np.pi / 320, pos, sides)
    wt = np.full(161, dz / 160)
    wt[[0, -1]] *= 0.5
    original, discrete = integrals(v, grid, grid[-1] - kinetic(v, grid), wt)
    initial, raw, _ = evaluate(x)

    # First match the momentum along the old velocity ray. The remaining
    # changes in the Fourier direction are small, even for a very thin layer.
    def radial(loggap):
        y = x.copy()
        y[j] = loggap
        return evaluate(y)[0] @ v

    x[j] = brentq(radial, -2 * (extent - 35), x[j])

    def residual(y):
        try:
            return evaluate(y)[0]
        except ValueError:
            # Reject an infeasible trial direction in the trust region.
            return np.full(len(p), 1e6)

    result = least_squares(
        residual,
        x,
        xtol=1e-13,
        gtol=1e-13,
        ftol=1e-13,
        x_scale="jac",
        bounds=(-np.inf, np.where(np.arange(10) == j, -1e-12, np.inf)),
    )
    residual, energy, vel = evaluate(result.x)
    loggap = result.x[j]
    if not result.success or max(abs(residual)) > 1e-8 or loggap / 2 < 35 - extent:
        raise RuntimeError("unresolved angular layer")
    return {
        "side": int(side),
        "direction_index": int(j),
        "coordinates": result.x.tolist(),
        "original_residual": max(abs(original - p)) / dz,
        "initial_gap": min(slack),
        "log_gap": loggap,
        "gap": np.exp(loggap),
        "velocity_change": max(abs(vel - v)),
        "discrete_excess": discrete,
        "reintegrated_excess": raw,
        "reconstructed_excess": energy,
        "reintegrated_residual": max(abs(initial)),
        "residual": max(abs(residual)),
    }


def direct_check(record):
    """Reintegrate the original momenta without Fourier subtraction, at 120 digits."""
    import mpmath as mp

    with mp.workdps(120):
        pos, target, old = [list(map(mp.mpf, a)) for a in record["state"]]
        slopes = [list(map(mp.mpf, a)) for a in record["slopes"]]
        solution = record["solve"]
        vel = list(map(mp.mpf, solution["coordinates"]))
        j = solution["direction_index"]
        gap = mp.exp(vel[j])
        vel[j] = old[j]
        a, b = [
            sum(t) for t in (slopes[solution["side"]][:5], slopes[solution["side"]][5:])
        ]
        u, w = sum(vel[:5]), sum(vel[5:])
        scale = mp.sqrt(
            (1 - gap) * (1 + a * a + b * b) / (u * u + w * w + (b * u - a * w) ** 2)
        )
        vel = [t * scale for t in vel]
        total = [mp.mpf(0)] * 10
        energy = mp.mpf(0)
        dz = mp.mpf(float(cn.q.waist.H / record["n"]))
        nodes, weights = np.polynomial.legendre.leggauss(16)
        edges = np.r_[np.arange(-180, -4), np.arange(-4, 0.01, 0.125)]
        for left, right in itertools.pairwise(edges):
            h = (right - left) / 2
            for x, weight in zip(nodes, weights, strict=True):
                phi = mp.pi / 2 * mp.exp(left + h * (x + 1))
                wt = (2 * dz / mp.pi) * phi * (h * weight)
                co, si = [mp.mpf(1)], [mp.mpf(0)]
                c, s = mp.cos(phi), mp.sin(phi)
                for _ in range(9):
                    c1, s1 = co[-1], si[-1]
                    co.append(c * c1 - s * s1)
                    si.append(s * c1 + c * s1)
                modes = [0, 2, 4, 6, 8, 1, 3, 5, 7, 9]
                f = [co[m] for m in modes]
                df = [-m * si[m] for m in modes]
                r = mp.fdot(pos[:5], f[:5])
                u = mp.fdot(vel[:5], f[:5])
                w = mp.fdot(vel[5:], f[5:])
                c = mp.fdot(pos[:5], df[:5]) / r
                e = mp.fdot(pos[5:], df[5:]) / r
                for side in slopes:
                    a = mp.fdot(side[:5], f[:5])
                    b = mp.fdot(side[5:], f[5:])
                    d2 = 1 + a * a + c * c - u * u
                    J = (a * b + c * e - u * w) / d2
                    root = mp.sqrt(1 + b * b + e * e - w * w - d2 * J * J)
                    p = r * mp.sqrt(d2) * (w - J * u) / root
                    pr = r * root * u / mp.sqrt(d2) - J * p
                    for m in range(10):
                        total[m] += wt * f[m] * (pr if m < 5 else p)
                    energy += wt * (
                        u * pr
                        + w * p
                        + r * mp.sqrt(d2) * root
                        - r * mp.sqrt(1 + a * a + c * c)
                    )
        return {
            "residual": float(
                max(abs(a - b) for a, b in zip(total, target, strict=True)) / dz
            ),
            "excess": float(energy),
        }


def save(records):
    for record in records:
        record["solve"] = reconstruct(record)
        record["check"] = reconstruct(record, 24, 360, 48)
        record["direct"] = direct_check(record)
    (cn.OUT / "layers.json").write_text(
        json.dumps(records, indent=2, allow_nan=False) + "\n"
    )


def main():
    report = json.loads((cn.OUT / "momentum.json").read_text())
    records = []
    for row in report["primary"] + report["short_checks"]:
        if row["modes"] != 5 or row["refine"] != 1 or row["cap"] != 160:
            continue
        n, fixed = row["n"], row["sector"] == "D"
        step = round(row["first_5_30"]["peak_time"] * 100)
        state, sample = snapshot(n, fixed, step + 1)
        records.append(extract(n, fixed, state, sample))
    records.sort(key=lambda r: (r["n"], r["sector"] == "D"))
    save(records)


if __name__ == "__main__":
    main()
