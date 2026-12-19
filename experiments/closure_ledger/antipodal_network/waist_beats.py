"""Independent weak-drive prediction from the free scalar and normal modes."""

import json

import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.signal import fftconvolve

from . import nonlinear_waist as waist

L = waist.scalar.L


def normal(s):
    """Jacobi ground state with a free waist and fixed rim."""

    def shoot(omega):
        def rhs(t, y):
            r = waist.A * np.cosh(t)
            return y[1], -(2 / np.cosh(t) ** 2 + (omega * r) ** 2) * y[0]

        return solve_ivp(
            rhs,
            (0, L),
            (1, 0),
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
            dense_output=True,
        )

    omega = brentq(lambda w: shoot(w).y[0, -1], 2, 4)
    f = shoot(omega).sol(s)[0]
    return omega, f / np.sqrt(trapezoid((waist.A * np.cosh(s) * f) ** 2, s))


def basis(fixed, n, count):
    """Scalar eigenfunctions in the neck, oriented from waist to rim."""
    s = np.linspace(0, L, n + 1)
    h = L / n
    r = np.r_[waist.A * np.cosh(s), 1 / np.cosh(s[-2::-1])]
    m = h * np.ones_like(r)
    m[[0, -1]] *= 0.5
    mass = m * r**2
    d = m * (1 + 2 / h**2)
    if fixed:
        d, mass = d[1:], mass[1:]
    lam, u = eigh_tridiagonal(
        d / mass,
        -1 / (h * np.sqrt(mass[1:] * mass[:-1])),
        select="i",
        select_range=(0, count - 1),
    )
    u /= np.sqrt(mass[:, None])
    if fixed:
        u = np.vstack([np.zeros(count), u])
    return s, np.sqrt(lam), u[: n + 1] * np.sign(u[n])


def signal(t, w):
    """Unit four-cycle drive convolved analytically with sin(wt)/w."""
    z = waist.carrier()
    stop = 8 * np.pi / z
    wall = np.minimum(t[:, None], stop)
    after = (t[:, None] - wall) * w
    x = np.zeros_like(after)
    for ratio, c in [
        (1, 3 / 8),
        (0.75, -0.25),
        (1.25, -0.25),
        (0.5, 1 / 16),
        (1.5, 1 / 16),
    ]:
        a = z * ratio
        x += (
            c
            * (
                (np.cos(a * wall) - np.cos(w * wall)) * np.cos(after)
                + (np.sin(w * wall) - a * np.sin(a * wall) / w) * np.sin(after)
            )
            / (w * w - a * a)
        )
    return x


def predict(fixed, n, count, step):
    s, w, v = basis(fixed, n, count)
    omega, f = normal(s)
    grad = np.gradient(v, s, axis=0, edge_order=2)
    weight = (L / n) * waist.A * f / (2 * (waist.A * np.cosh(s)) ** 2)
    weight[[0, -1]] *= 0.5
    coupling = v.T @ (weight[:, None] * v) - grad.T @ (weight[:, None] * grad)
    t = np.linspace(0, 25, round(25 / step) + 1)
    modes = signal(t, w) * v[-1]
    force = np.sum((modes @ coupling) * modes, axis=1)
    prediction = step * fftconvolve(force, np.sin(omega * t) / omega)[: len(t)]
    # Complex increment of (qdot+i omega q) exp(-i omega t) after switch-off.
    mask = t >= 2.0
    phase = np.exp(-1j * omega * t[mask])
    delta = trapezoid(phase * force[mask], t[mask])
    # Each real mode is Re(amplitude * exp(i w t)) after the drive ends.
    amp = (
        (signal(np.array([2.0]), w)[0] - 1j * np.diag(signal(2.0 + np.pi / (2 * w), w)))
        * v[-1]
        * np.exp(-2j * w)
    )
    detune = np.diff(w) - omega
    strength = np.diag(coupling, 1) * amp[1:] * amp[:-1].conj()
    beats = np.real(np.exp(1j * t[mask, None] * np.diff(w)) @ strength)
    adjacent = trapezoid(phase * beats, t[mask])
    return prediction[:: round(0.01 / step)], {
        "panels": n,
        "count": count,
        "step": step,
        "normal_frequency": omega,
        "increment": [delta.real, delta.imag],
        "adjacent_difference_increment": [adjacent.real, adjacent.imag],
        "residual_fraction": abs(delta - adjacent) / abs(delta),
        "pairs": [
            {
                "lower": i,
                "frequency": w[i],
                "gap": w[i + 1] - w[i],
                "detuning": d,
                "drive": abs(strength[i]),
            }
            for i, d in enumerate(detune[:8])
        ],
    }


def run(fixed):
    coarse, first = predict(fixed, 2048, 16, 0.002)
    prediction, second = predict(fixed, 4096, 32, 0.001)
    checks = []
    traces = [prediction]
    n = 128
    s = np.linspace(0, L, n + 1)
    _, f = normal(s)
    reference = waist.A * np.cosh(s)
    frozen = waist.evolve(n, fixed, 0.1, frozen=True)[0][:, 3]
    for drive in (0.02, 0.01, 0.005):
        rows, status, _, frames = waist.evolve(n, fixed, drive, snapshots=True)
        if status:
            raise RuntimeError("weak trial stopped")
        # Convert a graph displacement at fixed Z to a normal displacement.
        q = trapezoid((frames - reference) * f * reference**2 / np.cosh(s), s, axis=1)
        traces.append(q / drive**2)
        checks.append(
            {
                "drive": drive,
                "peak_shift": max(abs(rows[:, 1] - waist.A)),
                "rim_feedback_norm": np.linalg.norm(rows[:, 3] - drive / 0.1 * frozen),
                "relative_error": np.linalg.norm(traces[-1] - prediction)
                / np.linalg.norm(prediction),
            }
        )
    refined = []
    for n in (64, 256):
        s = np.linspace(0, L, n + 1)
        _, f = normal(s)
        reference = waist.A * np.cosh(s)
        rows, status, _, frames = waist.evolve(n, fixed, 0.005, snapshots=True)
        if status:
            raise RuntimeError("weak refinement stopped")
        q = trapezoid((frames - reference) * f * reference**2 / np.cosh(s), s, axis=1)
        refined.append(
            {
                "panels": n,
                "drive": 0.005,
                "relative_error": np.linalg.norm(q / 0.005**2 - prediction)
                / np.linalg.norm(prediction),
            }
        )
    return {
        "refined": refined,
        "coarse": first,
        "fine": second,
        "prediction_change": np.linalg.norm(coarse - prediction)
        / np.linalg.norm(prediction),
        "checks": checks,
    }, np.array(traces).T


if __name__ == "__main__":
    waist.OUT.mkdir(parents=True, exist_ok=True)
    results = {}
    for fixed, key in [(False, "N"), (True, "D")]:
        results[key], traces = run(fixed)
        np.savetxt(
            waist.OUT / f"beats_{key}.csv",
            traces[::5],
            delimiter=",",
            fmt="%.10g",
            header="unit prediction,projected shift divided by drive squared for drives 0.02 0.01 0.005 at t=0:0.05:25",
        )
    (waist.OUT / "beats.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
