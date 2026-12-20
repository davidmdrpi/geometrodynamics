"""Constrained shooting for full_history. Only the search needs a C++ compiler."""

import ctypes
import subprocess
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from numpy.linalg import norm

from .full_history import (
    A,
    B,
    I,
    T,
    a,
    b,
    birth,
    d,
    even,
    j,
    keep,
    m,
    m0,
    r,
    row,
    rs,
    save_field,
    start,
    u,
    w,
)

nh = int(sum(j > 0))
W = A.sum(0)[keep]
V = B.sum(0)[keep]
g = np.r_[d.source, r.g]


@lru_cache(maxsize=1)
def kernel():
    if (
        m > 600
        or not 0 < nh < m
        or not np.all(np.diff(j[:nh]) == 1)
        or not np.all(np.diff(j[nh:]) == -1)
    ):
        raise ValueError(
            "requires contiguous hard+ and soft- bands of at most 600 pairs"
        )
    with TemporaryDirectory() as tmp:
        lib = Path(tmp) / "step.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-march=native",
                "-ffast-math",
                "-O3",
                "-shared",
                "-fPIC",
                Path(__file__).with_name("history_step.cpp"),
                "-o",
                lib,
            ],
            check=True,
        )
        fun = ctypes.CDLL(str(lib)).run

    def ptr(n, dtype=float):
        return np.ctypeslib.ndpointer(dtype, 1, (n,), "C_CONTIGUOUS,ALIGNED")

    fun.argtypes = (
        [ctypes.c_int] * 4
        + [ptr(n) for n in (17, m, m, m, len(w), len(w))]
        + [ptr(n, complex) for n in (len(w), m, m, 2)]
        + [ptr(5)]
    )
    fun.restype = None
    return fun


def run(y, n, back=False, *, offset=0.0, impulse=False, resonator=rs):
    if not 0 < n < 2**30:
        raise ValueError("invalid step count")
    mech, x, q, p, z = y
    x, q, p, z = (t.copy() for t in (x, q, p, z))
    out = np.empty(5)
    params = np.array(
        [
            row["d"],
            np.pi if back else birth,
            -T if back else T,
            I,
            m0,
            resonator.omega,
            *resonator.direct[0],
            resonator.direct[1, 1],
            *resonator.link,
            d.source,
            *mech,
            offset,
        ]
    )
    kernel()(n, m, nh, len(x), params, j.astype(float), W, V, w, g, x, q, p, z, out)
    result = out[:4], x, q, p, z
    return (result, out[4]) if impulse else result


def res(s):
    mech, x, q, p, z = s
    field = np.where(even, p, q).view(float) / np.sqrt(2)
    return np.r_[
        field,
        (mech[1] - mech[0] - np.pi) * 20,
        (mech[2] + u) * 40,
        (mech[3] - u) * 40,
        (w @ abs(x) ** 2 - w[0]) / w[0],
        z[1].real,
        z[1].imag,
    ]


def pack(gq, gp):
    return np.r_[np.where(even, gp, gq).view(float), np.where(even, gq, gp).view(float)]


def contact_normals():
    # Pull back the real and imaginary converter displacements and the
    # real bank displacement for each band to interaction coordinates.
    rows = []
    for band in (slice(0, nh), slice(nh, None)):
        wa = W[band] * np.exp(1j * j[band] * row["d"])
        for v in (wa, 1j * wa, V[band]):
            normal = np.zeros(m, complex)
            normal[band] = v.conj()
            rows.append(pack(a * normal, -b * normal))
    return np.linalg.qr(np.array(rows).T)[0]


F = contact_normals()


def project(y):
    return y - y @ F @ F.T


def jt(s, z, n, soft=0.0):
    """Apply the transpose Jacobian using symplecticity of the split map.

    Convert a terminal covector to a Hamiltonian tangent vector. Differentiate
    the inverse flow along it, then undo the symplectic rotation at birth.
    Mechanical momentum uses physical units, oscillator action uses units of I.
    """
    dq = np.where(even, z[:-6].view(complex), 0) / np.sqrt(2)
    dp = np.where(even, 0, -z[:-6].view(complex)) / np.sqrt(2)
    dx = -1j * z[-3] * s[1] * w / w[0]
    dt = I * np.array([40 * z[-5], 40 * z[-4], 20 * z[-6], -20 * z[-6]])
    v = dt, dx, dq, dp, np.array([complex(*z[-2:]), 0])
    h = 2e-6 / np.hypot(norm(z), soft)
    plus = run([i + h * k for i, k in zip(s, v)], n, True, offset=h * I * soft)
    minus = run([i - h * k for i, k in zip(s, v)], n, True, offset=-h * I * soft)
    q, p = [(plus[i] - minus[i]) * (np.sqrt(2) / (2 * h)) for i in (2, 3)]
    return project(pack(b * q - a * p, a * q + b * p))


def refresh(H, s, n):
    for k in range(-6, 0):
        H[k] = jt(s, np.eye(1, len(H), len(H) + k)[0], n)


def secant(H, v, dz):
    H += np.outer(dz - H @ v, v) / (v @ v)


def warmup(y, H, n):
    """Penalize total incoming action in the linearized subproblems."""
    s = run(start(y), n)
    z = res(s)
    for i in range(55):
        if i % 4 == 0:
            refresh(H, s, n)
        damp = max(0.002, min(0.08, norm(z) * 0.4 + 0.07 * 0.86**i))

        def dual(H, damp, z, y):
            G = project(H)
            return G, np.linalg.solve(G @ H.T + damp**2 * np.eye(len(z)), z - H @ y)

        _, lam = dual(H, damp, z, y)
        direction = lam / norm(lam)
        H += np.outer(direction, jt(s, direction, n) - direction @ H)
        G, lam = dual(H, damp, z, y)
        dy = -G.T @ lam - y
        c = min(1, 0.22 / norm(dy))
        for _ in range(5):
            v = c * dy
            ss = run(start(y + v), n)
            zz = res(ss)
            if (
                norm(zz) ** 2 + damp**2 * norm(y + v) ** 2
                < norm(z) ** 2 + damp**2 * norm(y) ** 2
            ):
                break
            c *= 0.5
        secant(H, v, zz - z)
        y, z, s = y + v, zz, ss
    return y


def refine(y, H, n):
    """Remove the action penalty and solve for a small residual."""
    s = run(start(y), n)
    z = res(s)
    for i in range(60):
        if norm(z) < 1e-10:
            return y
        if i % 10 == 0:
            refresh(H, s, n)
        damp = min(0.03, norm(z) * 0.3)
        for _ in range(5):
            dy = -H.T @ np.linalg.solve(H @ H.T + damp**2 * np.eye(len(z)), z)
            for c in [1, 0.5, 0.25, 0.125, 0.0625]:
                v = c * dy
                ss = run(start(y + v), n)
                zz = res(ss)
                if norm(zz) < norm(z) * (1 - 0.1 * c):
                    break
            dz = zz - z
            secant(H, v, dz)
            if norm(zz) < norm(z):
                break
            direction = dz / norm(dz)
            H += np.outer(direction, jt(s, direction, n) - direction @ H)
            damp *= 2
        else:
            break
        y, z, s = y + v, zz, ss
    raise RuntimeError((n, norm(z)))


def extrapolate(y, n, fun=None):
    """Cancel the leading two even powers of step size in the residual."""
    low, mid, high = [
        res(run(start(y), k)) if fun is None else fun(y, k) for k in [n, 2 * n, 4 * n]
    ]
    return (low - 20 * mid + 64 * high) / 45


def solve(folder):
    folder.mkdir(exist_ok=True, parents=True)
    y = np.zeros(4 * m)
    n = 8192
    s = run(start(y), n)
    H = np.stack([jt(s, z, n) for z in np.eye(2 * m + 6)])
    y = warmup(y, H, n)
    for n in (8192, 16384, 32768):
        y = refine(y, H, n)
        print("split", n, norm(res(run(start(y), n))), y @ y, flush=True)
    save_field(folder / "coarse.csv", y)
    refresh(H, run(start(y), 32768), 32768)
    for n in (16384, 32768, 65536):
        z = extrapolate(y, n)
        for _ in range(25):
            if norm(z) < 1e-10:
                break
            v = -H.T @ np.linalg.solve(H @ H.T, z)
            zz = extrapolate(y + v, n)
            secant(H, v, zz - z)
            y, z = y + v, zz
        else:
            raise RuntimeError((n, norm(z)))
        print("extrapolated", n, norm(z), y @ y, flush=True)
    save_field(folder / "birth.csv", y)

    save_field(folder / "recoil.csv", constrain_recoil(y, H))


def with_recoil(y, n):
    s, kick = run(start(y), n, impulse=True)
    return np.r_[res(s), 100 * (kick + row["launch"][1])]


def constrain_recoil(y, H):
    """Exploratory continuation with the measured soft impulse imposed."""
    base = np.zeros(len(H))
    H = np.vstack([H, np.zeros(4 * m)])
    for n in (16384, 32768, 65536):
        z = extrapolate(y, n, with_recoil)
        for i in range(45):
            print("recoil", n, i, norm(z), z[-1], y @ y, flush=True)
            if norm(z) < 1e-10:
                break
            if i % 8 == 0:
                s = run(start(y), 32768)
                refresh(H[:-1], s, 32768)
                H[-1] = jt(s, base, 32768, 100)
            v = -H.T @ np.linalg.solve(H @ H.T, z)
            zz = extrapolate(y + v, n, with_recoil)
            secant(H, v, zz - z)
            y, z = y + v, zz
        else:
            raise RuntimeError((n, norm(z)))
    return y


if __name__ == "__main__":
    import sys

    solve(Path(sys.argv[1]))
