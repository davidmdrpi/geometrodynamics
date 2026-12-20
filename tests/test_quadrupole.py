"""Independent action, Fourier minima, symmetry and convergence checks."""

import ctypes as ct
import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import quadrupole as q
from experiments.closure_ledger.antipodal_network import quadrupole_weak as weak

compiler = pytest.mark.skipif(
    shutil.which("g++") is None, reason="angular solver requires g++"
)


def action(y, root):
    """Full-circle integral via metric determinants, without cofactor identities."""
    n = len(y) // 2
    dz = q.waist.H / n
    db = (np.pi / 2 - 1) / n
    # 24 periodic points equal six trapezoidal panels per quadrant.
    phi = np.arange(24) * np.pi / 12
    m = np.array([0, 2, 1, 3])
    f = np.cos(np.outer(m, phi))
    df = -m[:, None] * np.sin(np.outer(m, phi))

    def expand(a, b):
        return y[:, a:b] @ f[a % 4 : a % 4 + 2], y[:, a:b] @ df[a % 4 : a % 4 + 2]

    r, rp = expand(0, 2)
    v, vp = expand(2, 4)
    u, _ = expand(4, 6)
    w, _ = expand(6, 8)
    a, b = np.diff(r[: n + 1], axis=0) / dz, np.diff(v[: n + 1], axis=0) / dz
    band = np.diff(v[n:], axis=0) / db
    result = 0
    for j in range(2):
        row = slice(j, j + n)
        dr = np.stack((u[row], a, rp[row]), axis=-1)
        dv = np.stack((w[row], b, vp[row]), axis=-1)
        g = dr[..., None, :] * dr[..., None]
        g[..., 0, 0] -= 1
        g[..., 1, 1] += 1
        g[..., 2, 2] += r[row] ** 2
        if root:
            extended = g + dv[..., None, :] * dv[..., None]
            density = np.sqrt(-np.linalg.det(extended))
        else:
            kinetic = np.einsum("...i,...ij,...j->...", dv, np.linalg.inv(g), dv)
            density = np.sqrt(-np.linalg.det(g)) * (1 + kinetic / 2)
        result -= dz * np.sum(np.mean(density, axis=1))
        row = slice(n + j, 2 * n + j)
        result += (
            db
            / 2
            * np.sum(
                np.mean(
                    r[row] * (w[row] ** 2 - band**2) - vp[row] ** 2 / r[row], axis=1
                )
            )
        )
    return result


def gradient(y, root):
    grad = np.empty_like(y)
    for idx in np.ndindex(y.shape):
        state = y.astype(complex)
        state[idx] += 1e-20j
        grad[idx] = action(state, root).imag / 1e-20
    return grad


@compiler
@pytest.mark.parametrize("fixed", [False, True])
@pytest.mark.parametrize("root", [False, True])
def test_full_metric_variation(fixed, root):
    n = 4
    y = np.zeros((2 * n + 1, 8))
    y[: n + 1, 0] = q.waist.A * np.cosh(np.linspace(0, weak.beats.L, n + 1))
    y[n:, 0] = np.sin(np.linspace(1, np.pi / 2, n + 1))
    rest = gradient(y, root)
    rng = np.random.default_rng(408)
    y[:n, :2] += rng.normal(size=(n, 2)) * 0.01
    y[:n, 4:6] = rng.normal(size=(n, 2)) * 0.09
    y[:, 2:4] = rng.normal(size=(len(y), 2)) * 0.012
    y[:, 6:] = rng.normal(size=(len(y), 2)) * 0.12
    if fixed:
        y[0, 2:4] = y[0, 6:] = 0
    fun = q.library().angular_acceleration
    fun.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 2 + [ct.c_int]
    acc = np.empty((len(y), 4))
    assert fun(n, fixed, 6, y.ctypes.data, acc.ctypes.data, root) == 0
    rate = np.column_stack([y[:, 4:], acc])
    step = 1e-6
    dp = (gradient(y + step * rate, root) - gradient(y - step * rate, root)) / (
        2 * step
    )
    residual = dp[:, 4:] - gradient(y, root)[:, :4] + rest[:, :4]
    assert np.max(abs(residual[:n, :2])) < 2e-9
    assert np.max(abs(residual[int(fixed) :, 2:])) < 2e-9
    assert not acc[n:, :2].any()
    if fixed:
        assert not acc[0, 2:].any()


@compiler
def test_extrema_including_rotated_pinch():
    fun = q.library().angular_minimum
    fun.argtypes = [ct.c_void_p]
    fun.restype = ct.c_double
    rng = np.random.default_rng(408)
    for k in range(5):
        for _ in range(16):
            a = np.zeros(5)
            a[: k + 1] = rng.normal(size=k + 1)
            poly = np.polynomial.Chebyshev(a)
            roots = poly.deriv().roots()
            interior = roots[np.isreal(roots) & (abs(roots) < 1)].real
            assert fun(a.ctypes.data) == pytest.approx(
                min(poly(np.r_[-1, 1, interior])), abs=1e-11
            )


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_circular_limit_and_reversal(fixed):
    # Both time steps equal 0.005 on this grid.
    original = q.waist.evolve(20, fixed, 0.18, end=3)[0]
    coupled, status, _ = q.evolve(20, fixed, 0.18, modes=1, end=3)
    assert status == 0
    assert coupled[:, [5, 8, 11, 12, 13]] == pytest.approx(
        original[:, [1, 3, 4, 5, 6]], abs=2e-11
    )
    rows, code, echo = q.evolve(36, fixed, 0.15, modes=2, end=3, reverse=True, refine=2)
    assert code == 0 and echo < 1e-6
    assert np.max(abs(rows[:, 9])) > 1e-6
    assert rows[-1, 14] / rows[-1, 13] < 2e-6


def test_area_obstruction():
    phi = np.linspace(0, 2 * np.pi, 4096, endpoint=False)
    # A moving oval can narrow on one side while preserving enclosed area.
    r = 0.7 + 0.13 * np.cos(2 * phi)
    rz = 0.1 - 0.34 * np.cos(2 * phi)
    rp = -0.26 * np.sin(2 * phi)
    effective = np.sqrt(np.mean(r * r))
    lhs = np.mean(np.sqrt(r * r * (1 + rz**2) + rp**2))
    assert lhs > np.hypot(effective, np.mean(r * rz))
    assert min(r) < effective


@pytest.mark.parametrize("key", ["N", "D"])
def test_small_signal(key):
    row = json.loads((q.OUT / "weak.json").read_text())[key]
    predicted, frequency = weak.prediction(key == "D", 1024, 16, 24, 0.002)
    assert frequency == pytest.approx(4.09765, abs=1e-5)
    ref = np.loadtxt(q.OUT / f"weak_{key}.csv", delimiter=",")[:, 0]
    assert np.linalg.norm(predicted[::5] - ref) / np.linalg.norm(ref) < 0.005
    for field, scale in [("peak_oval", 4), ("peak_third", 8)]:
        v = np.array([r[field] for r in row["checks"][:3]])
        assert v[:-1] / v[1:] == pytest.approx([scale, scale], rel=0.012)
    assert row["checks"][-1]["relative_error"] < 0.006


@pytest.mark.parametrize("key", ["N", "D"])
def test_local_and_mean_minima(key):
    rows = json.loads((q.OUT / "response.json").read_text())
    trials = {
        (r["n"], r["modes"], r["level"]): r
        for r in rows
        if r["sector"] == key and r["panels"] == 2 * r["modes"] and r["refine"] == 1
    }
    for k in range(2, 6):
        r = trials[128, k, 0.5]
        assert r["stop"] == "complete"
        assert r["min_radius"] < r["circular_min"] - 0.007
        assert abs(r["min_mean"] - r["circular_min"]) < 0.001
        assert r["axial_fraction"] == 0 and r["max_min_after"] > q.waist.A
        assert r["relative_work_error"] < 1e-6
        assert trials[128, k, 1]["stop"] == "hyperbolicity"
    assert (
        abs(trials[128, 5, 0.5]["min_radius"] - trials[128, 4, 0.5]["min_radius"])
        < 0.0001
    )
    assert (
        abs(trials[128, 2, 0.5]["min_radius"] - trials[256, 2, 0.5]["min_radius"])
        < 0.0002
    )


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_projected_canonical_legendre_map(fixed):
    """Supply p from the extended metric. Recover v and the full momentum rate."""
    from experiments.closure_ledger.antipodal_network import canonical_neck as cn

    n = 4
    y = np.zeros((2 * n + 1, 8))
    y[: n + 1, 0] = q.waist.A * np.cosh(np.linspace(0, weak.beats.L, n + 1))
    y[n:, 0] = np.sin(np.linspace(1, np.pi / 2, n + 1))
    rest = gradient(y, True)
    rng = np.random.default_rng(411)
    y[:n, :2] += rng.normal(size=(n, 2)) * 0.012
    y[:n, 4:6] = rng.normal(size=(n, 2)) * 0.11
    y[:, 2:4] = rng.normal(size=(len(y), 2)) * 0.018
    y[:, 6:] = rng.normal(size=(len(y), 2)) * 0.18
    if fixed:
        y[0, 2:4] = y[0, 6:] = 0
    g = gradient(y, True)
    state = np.column_stack((y[:, :4], g[:, 4:]))
    rate = g[:, :4] - rest[:, :4]
    rate[n:, :2] = state[n:, 4:6] = 0
    if fixed:
        rate[0, 2:] = state[0, 6:] = 0
    fun = cn.library().canonical_rhs
    fun.argtypes = [ct.c_int, ct.c_int, ct.c_void_p, ct.c_void_p]
    out = np.empty_like(state)
    assert fun(n, fixed, state.ctypes.data, out.ctypes.data) == 0
    assert out[:, :4] == pytest.approx(y[:, 4:], abs=2e-9)
    assert out[:, 4:] == pytest.approx(rate, abs=2e-9)
