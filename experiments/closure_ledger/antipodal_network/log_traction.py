"""Independent angular integration of the saved-state traction."""

import json

import numpy as np
from scipy.fft import dct

from . import canonical_layer as layer
from . import log_neck as log


def reference(record):
    """Differentiate -sqrt(-det) with fixed velocities at the saved log solution."""
    pos, _, old = np.array(record["state"])
    sides = np.array(record["slopes"])
    dz = log.cn.q.waist.H / record["n"]
    sol = record["check"]
    v = np.array(sol["coordinates"])
    j = sol["direction_index"]
    gap = np.exp(v[j])
    v[j] = old[j]
    side = sol["side"]
    degree = 48
    base = layer.geometry(np.arange(degree + 1) * np.pi / (2 * degree), pos, sides)
    denom = base[-1][side, 0]
    v *= np.sqrt((1 - gap) * denom / layer.kinetic(v, base)[side, 0])
    values = base[-1] - layer.kinetic(v, base)
    coeff = dct(values, type=1, axis=1) / degree
    coeff[:, [0, -1]] *= 0.5
    phi, wt = layer.rule(20, 240)
    values[side, 0] = denom * gap
    rad = values[:, :1] - 2 * coeff @ (
        np.sin(np.arange(degree + 1)[:, None] * phi) ** 2
    )
    if rad.min() <= 0:
        raise ValueError("nonpositive determinant")
    # Use the independently reconstructed denominator only. The numerator
    # of d sqrt(R) = dR / (2 sqrt(R)) comes from the full induced metric.
    m = np.r_[np.arange(0, 10, 2), np.arange(1, 10, 2)][:, None]
    f = np.cos(m * phi)
    df = -m * np.sin(m * phi)
    u = v[:5] @ f[:5]
    w = v[5:] @ f[5:]

    def determinant(q, grad):
        r = q[:5] @ f[:5]
        a, b = grad[:, :5] @ f[:5], grad[:, 5:] @ f[5:]
        dr = np.stack(np.broadcast_arrays(u, a, q[:5] @ df[:5]), axis=-1)
        dv = np.stack(np.broadcast_arrays(w, b, q[5:] @ df[5:]), axis=-1)
        metric = dr[..., None] * dr[..., None, :] + dv[..., None] * dv[..., None, :]
        metric[..., 0, 0] -= 1
        metric[..., 1, 1] += 1
        metric[..., 2, 2] += r * r
        return -np.linalg.det(metric)

    result = np.zeros((3, 10))
    h = 1e-18
    for node in range(0 if len(sides) == 2 else 1, 3):
        for k in range(10):
            q = pos.astype(complex)
            slopes = sides.astype(complex)
            if node == 1:
                q[k] += 1j * h
            if len(sides) == 2:
                slopes[0, k] += 1j * h * ((node == 1) - (node == 0)) / dz
            slopes[-1, k] += 1j * h * ((node == 2) - (node == 1)) / dz
            dr = determinant(q, slopes).imag / h
            result[node, k] = -dz / np.pi * np.sum(wt * dr / np.sqrt(rad))
    return result.ravel()


def compare(record):
    truth = reference(record)
    scale = max(abs(truth))
    checks = []
    for order, cut in [(0, 5e-5), (10, 5e-5), (16, 2.5e-5)]:
        r = log.patch(record, order, cut)
        checks.append(
            {
                "order": order,
                "cut": cut if order else None,
                "log_gap": r[0],
                "excess": r[1],
                "force": list(r[12:]),
                "relative_error": max(abs(r[12:] - truth)) / scale,
            }
        )
    return {
        "sector": record["sector"],
        "n": record["n"],
        "time": record["time"],
        "reference": list(truth),
        "rules": checks,
    }


def main():
    records = json.loads((log.cn.OUT / "layers.json").read_text())
    log.OUT.mkdir(exist_ok=True, parents=True)
    (log.OUT / "traction.json").write_text(
        json.dumps([compare(r) for r in records], indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
