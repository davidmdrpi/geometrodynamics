"""Frozen moving-frame energy and isolated packet tests for real converters."""

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from .passive_converter import CARRIER, launch, save, spring, static
from .reciprocal_storage import basis


def channels(design):
    j, A, B, _ = basis(design)
    keep = (A[0] != 0) | (A[3] != 0)
    return j[keep], A[[0, 3]][:, keep], B[0, keep] * np.sqrt(2)


def energy_limit(design):
    """Schur complement at zero frequency, exact in the truncated basis."""
    j, W, _ = channels(design)
    scale = np.sqrt(2 * (W**2 @ (1 / abs(j))))
    shift = np.linalg.eigvalsh(scale[:, None] * design.reflector() * scale)[0]
    return np.sqrt(1 + shift)


def gap_margin(design, v):
    """Maximize the positivity margin of H - z J inside the free gap."""
    j, W, _ = channels(design)
    a, b = abs(j) - v * j, abs(j) + v * j
    R = design.reflector()

    def deficit(z):
        s = np.sqrt((W**2) @ (1 / (a - z) + 1 / (b + z)))
        return -1 - np.linalg.eigvalsh(s[:, None] * R * s)[0]

    opt = minimize_scalar(deficit, method="bounded", bounds=(-b.min(), a.min()))
    return -opt.fun, opt.x


def matrices(design, v, resonator=None):
    j, W, _ = channels(design)
    a, b = abs(j) - v * j, abs(j) + v * j
    R = design.reflector()
    if resonator is not None:
        a, b = np.append(a, resonator.omega), np.append(b, resonator.omega)
        W = np.pad(W, ((0, 1), (0, 1)))
        W[-1, -1] = 1
        R = resonator.potential()
    K = W.T @ R @ W
    H = np.block([[np.diag(a) + K, K], [K, np.diag(b) + K]])
    L = H.copy()
    L[len(a) :] *= -1
    return H, L


def spectrum(design, speed, resonator=None):
    H, L = matrices(design, speed, resonator)
    eig = np.linalg.eigvals(L)
    i = np.argmax(eig.imag)
    return {
        "v": speed,
        "dimension": len(L),
        "energy_floor": np.linalg.eigvalsh(H)[0],
        "growth": eig[i].imag,
        "frequency": eig[i].real if eig[i].imag > 1e-7 else None,
    }


def packet(design, resonator=None, v=0.802, half=1.45):
    """Focus a free, forward source-profile packet at t=0. Measure at +half."""
    j, _, packet0 = channels(design)
    H, L = matrices(design, v, resonator)
    n = len(L) // 2
    y = np.zeros(2 * n, complex)
    y[: len(j)] = packet0 * np.exp(1j * half * (abs(j) - v * j))
    start = np.vdot(y, H @ y).real
    eig, U = np.linalg.eig(L)
    out = U @ (np.exp(-2j * half * eig) * np.linalg.solve(U, y))
    end = np.vdot(out, H @ out).real
    soft = np.flatnonzero(j < 0)
    return {
        "energy_in": start,
        "relative_error": abs(end / start - 1),
        "backward_action": np.linalg.norm(out[soft]) ** 2,
        "backward_free_energy_fraction": (
            (abs(j[soft]) - v * j[soft]) @ abs(out[soft]) ** 2
        )
        / start,
        "auxiliary": np.linalg.norm(out[[n - 1, -1]]) ** 2
        if resonator is not None
        else 0.0,
    }


def run():
    design, _ = launch.setup()
    res = spring(design)
    limit = energy_limit(design)
    gap = brentq(lambda v: gap_margin(design, v)[0], 0.90, 0.95)
    speeds = (0.0, 0.802, 0.954082, 0.97)
    cases = {
        "original": (design, None),
        "spring": (design, res),
        "static": (static(design), None),
    }
    results = {
        "carrier": CARRIER,
        "pole": res.omega,
        "direct": res.direct.tolist(),
        "link": res.link.tolist(),
        "match_error": np.max(abs(res.response(CARRIER) - design.reflector())),
        "energy_limit": limit,
        "gap_limit": gap,
        "gap_frequency": gap_margin(design, gap)[1],
        "threshold_checks": [
            spectrum(design, v) for v in (limit, gap - 0.0001, gap + 0.0001)
        ],
    }
    for name, (d, r) in cases.items():
        results[name] = {
            "spectra": [spectrum(d, v, r) for v in speeds],
            "packet": packet(d, r),
        }
        print(name, results[name], flush=True)
    save("spectrum", results)


if __name__ == "__main__":
    run()
