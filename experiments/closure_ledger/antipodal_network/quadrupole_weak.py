"""Independent weak-wave prediction of the oval amplitude at the waist."""

import json

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.signal import fftconvolve

from . import quadrupole as quad
from . import waist_beats as beats


def prediction(fixed, n, scalar_modes, normal_modes, dt):
    s, w, v = beats.basis(fixed, n, scalar_modes)
    rho = quad.waist.A * np.cosh(s)
    ds = beats.L / n
    weights = np.full(n, ds)
    weights[0] *= 0.5
    mass = weights * rho[:-1] ** 2
    # Neumann waist, pinned rim. The extra four comes from angular winding two.
    diag = (2 / ds**2 + 4 - 2 / np.cosh(s[:-1]) ** 2) * weights
    lam, u = eigh_tridiagonal(
        diag / mass,
        -1 / (ds * np.sqrt(mass[1:] * mass[:-1])),
        select="i",
        select_range=(0, normal_modes - 1),
    )
    u /= np.sqrt(mass[:, None])
    omega = np.sqrt(lam)
    grad = np.gradient(v, s, axis=0, edge_order=2)
    force = -weights * quad.waist.A / (2 * rho[:-1] ** 2)
    overlaps = np.array(
        [
            v[:-1].T @ (a[:, None] * v[:-1]) + grad[:-1].T @ (a[:, None] * grad[:-1])
            for a in (force[:, None] * u).T
        ]
    )
    t = np.linspace(0, 25, round(25 / dt) + 1)
    q = beats.signal(t, w) * v[-1]
    projected = np.column_stack([np.sum((q @ block) * q, axis=1) for block in overlaps])
    kernel = np.sin(t[:, None] * omega) / omega
    radial = dt * fftconvolve(projected, kernel, axes=0)[: len(t)]
    return (radial @ u[0])[:: round(0.01 / dt)], omega[0]


def run(fixed):
    proxy, _ = prediction(fixed, 1024, 16, 24, 0.002)
    q2, freq = prediction(fixed, 2048, 32, 48, 0.001)
    data = {
        "omega": freq,
        "prediction_change": np.linalg.norm(q2 - proxy) / np.linalg.norm(q2),
        "checks": [],
    }
    traces = [q2]
    for n, j in [(64, 0.04), (64, 0.02), (64, 0.01), (128, 0.01), (256, 0.01)]:
        rows, status, _ = quad.evolve(n, fixed, j)
        if status:
            raise RuntimeError("interrupted weak trial")
        result = rows[:, 6] / j**2
        traces.append(result)
        data["checks"].append(
            {
                "n": n,
                "drive": j,
                "peak_oval": max(abs(rows[:, 6])),
                "peak_third": max(abs(rows[:, 9])),
                "relative_error": np.linalg.norm(q2 - result) / np.linalg.norm(q2),
            }
        )
    return data, np.array(traces).T


if __name__ == "__main__":
    quad.OUT.mkdir(exist_ok=True, parents=True)
    result = {}
    for fixed, key in [(False, "N"), (True, "D")]:
        result[key], traces = run(fixed)
        np.savetxt(
            quad.OUT / f"weak_{key}.csv",
            traces[::5],
            delimiter=",",
            fmt="%.10g",
            header="r2 divided by drive squared every 0.05. Prediction then checks in weak.json order",
        )
    (quad.OUT / "weak.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
