"""Local frozen-velocity stability test of the real converter alone."""

import json

import numpy as np
from scipy.optimize import root

from .launch_phase import OUT, cycle, orbit, save, setup, transport
from .reciprocal_storage import basis, evolve


def instability(v, fields=None):
    """Two-channel secular equation and independent doubled matrix spectrum."""
    d = setup()[0]
    j, A, _, _ = basis(d)
    # Independent signed rows hard+, soft- and their conjugate partners.
    subset = (A[0] != 0) | (A[3] != 0)
    rows = A[[0, 3]][:, subset]
    opposite = {k: i for i, k in enumerate(j)}
    j = j[subset]
    D = abs(j) - v * j
    reverse = abs(j) + v * j
    R = d.reflector()

    def secular(pair):
        z = pair[0] + 1j * pair[1]
        response = rows**2 @ (1 / (D - z) + 1 / (reverse + z))
        value = np.linalg.det(np.eye(2) + response[:, None] * R)
        return [value.real, value.imag]

    solution = root(secular, [10.0, 21.0], tol=1e-11)
    if not solution.success:
        raise RuntimeError(solution.message)
    pole = complex(*solution.x)
    K = rows.T @ R @ rows
    H = np.diag(D) + K
    # Conjugate channel supplies the reflected eigenvalues with the same growth.
    matrix = np.block([[H, K], [-K, -np.diag(reverse) - K]])
    if fields is None:
        eig = np.linalg.eigvals(matrix)
    else:
        eig, V = np.linalg.eig(matrix)
    closest = eig[np.argmin(abs(eig - pole))]
    result = {
        "v": v,
        "frequency": pole.real,
        "growth": pole.imag,
        "det_residual": np.linalg.norm(solution.fun),
        "dense_difference": abs(closest - pole),
        "max_growth": eig.imag.max(),
    }

    if fields is not None:
        i = np.argmax(eig.imag)
        neg = [opposite[-k] for k in j]

        def pack(f):
            return np.r_[f[subset], f[neg].conj()]

        def bands(y):
            hard = np.tile(abs(j) > 500, 2)
            return [
                np.linalg.norm(y[hard]) ** 2,
                np.linalg.norm(y[len(j) :][j < 0]) ** 2,
            ]

        y0, y1 = map(pack, fields)
        coeff = np.linalg.solve(V, y0)
        dt = 0.05
        coeff *= np.exp(-1j * dt * eig)
        predicted = V @ coeff
        removed = predicted - V[:, i] * coeff[i]
        result["replay"] = {
            "initial": bands(y0),
            "coupled": bands(y1),
            "frozen": bands(predicted),
            "without_fastest": bands(removed),
            "condition": np.linalg.cond(V),
            "unstable_count": int(np.sum(eig.imag > 1e-6)),
        }
    return result


def replay():
    row = orbit(0.802)
    d, r = setup()
    samples = []

    def snapshot(t, p, f):
        samples.append((t, p / cycle.H(t, p, 1.0), f))

    evolve(
        row,
        d,
        65536,
        rim=r,
        source_phase=transport(row)["source_phase"],
        real_converter=True,
        real_source=True,
        field_sample=snapshot,
    )
    v = samples[0][1]
    result = instability(v, [x[2] for x in samples])
    result["sample_times"] = [x[0] for x in samples]
    print(result)
    save("replay", result)


def run():
    controls = json.loads((OUT / "isolate.json").read_text())
    row = orbit(0.802)
    p0 = cycle.expansion(row["launch"], row["d"], row["birth"])[-1].a.p
    data = []
    for c in controls:
        if not c["converter"]:
            continue
        pair = []
        for key in ("reunion", "after"):
            snap = c[key]
            p = p0 + snap["A_kick"]
            pair.append(instability(p / cycle.H(snap["eta"], p, 1.0)))
        growth = sum(x["growth"] for x in pair)
        example = {
            "source": c["source"],
            "roots": pair,
            "frozen_estimate": np.exp(0.05 * growth),
            "hard_ratio": c["after"]["hard"] / c["reunion"]["hard"],
            "forward_ratio": c["after"]["forward"] / c["reunion"]["forward"],
        }
        print(example)
        data.append(example)
    save("stability", data)


if __name__ == "__main__":
    run()
    replay()
