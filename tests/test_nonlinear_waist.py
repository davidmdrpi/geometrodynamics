"""Energy barrier, independent action variation and weak-drive tests."""

import ctypes as ct
import json
import shutil

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from experiments.closure_ledger.antipodal_network import distributed_traction as stress
from experiments.closure_ledger.antipodal_network import nonlinear_waist as model
from experiments.closure_ledger.antipodal_network import waist_beats as beats

compiler = pytest.mark.skipif(
    shutil.which("g++") is None, reason="waist solver requires g++"
)


def test_sharp_area_floor():
    for a in (model.A, model.THIN):
        assert a * np.cosh(model.H / a) == pytest.approx(model.R, abs=1e-12)
        area = quad(lambda z, a=a: 2 * a * np.cosh(z / a) ** 2, 0, model.H)[0]
        assert area == pytest.approx(model.floor(a), abs=1e-12)
    assert model.bound(0.5 * model.BARRIER) == pytest.approx(0.46069, abs=0.0001)
    assert model.bound(model.BARRIER) is None
    # Off-center minimum with a nonmonotone path.
    z = np.linspace(0, model.H, 101)
    r = model.R - 0.46 * np.sin(np.pi * z / model.H) ** 2
    area = (r[1:] + r[:-1]) @ np.hypot(np.diff(r), np.diff(z))
    assert area > model.floor(min(r))


def action(state):
    """Endpoint quadrature of the induced metric evaluated via determinants."""
    n = (len(state) - 1) // 2
    dz = model.H / n
    db = (np.pi / 2 - 1) / n
    value = 0
    for i in range(n):
        a, b = (state[i + 1, :2] - state[i, :2]) / dz
        for r, v, u, w in state[i : i + 2]:
            metric = np.array([[-1 + u * u, u * a], [u * a, 1 + a * a]])
            d = np.sqrt(-np.linalg.det(metric))
            grad = np.array([w, b])
            value -= (
                dz
                / 2
                * r
                * d
                * (2 + (grad @ np.linalg.solve(metric, grad) + (v / r) ** 2) / 2)
            )
    for i in range(n, 2 * n):
        b = (state[i + 1, 1] - state[i, 1]) / db
        for r, v, _, w in state[i : i + 2]:
            value += db / 4 * r * (w * w - b * b - (v / r) ** 2)
    return value


def gradient(s):
    grad = np.empty_like(s)
    for idx in np.ndindex(s.shape):
        t = s.astype(complex)
        t[idx] += 1e-20j
        grad[idx] = action(t).imag / 1e-20
    return grad


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_coupled_euler_lagrange(fixed):
    n = 5
    s = np.zeros((2 * n + 1, 4))
    s[: n + 1, 0] = model.A * np.cosh(np.linspace(0, beats.L, n + 1))
    s[n:, 0] = np.sin(np.linspace(1, np.pi / 2, n + 1))
    rest = gradient(s)
    rng = np.random.default_rng(408)
    s[:n, 0] += rng.normal(size=n) * 0.008
    s[:n, 2] = rng.normal(size=n) * 0.15
    s[:, 1] = rng.normal(size=len(s)) * 0.023
    s[:, 3] = rng.normal(size=len(s)) * 0.17
    if fixed:
        s[0, 1::2] = 0
    acc = np.zeros((len(s), 2))
    probe = model.library().waist_acceleration
    probe.argtypes = [ct.c_int, ct.c_int, ct.c_void_p, ct.c_void_p]
    assert probe(n, fixed, s.ctypes.data, acc.ctypes.data) == 0
    ds = np.column_stack([s[:, 2:], acc])
    h = 1e-6
    dp = (gradient(s + h * ds) - gradient(s - h * ds)) / (2 * h)
    residual = dp[:, 2:] - gradient(s)[:, :2] + rest[:, :2]
    assert np.max(abs(residual[:n, 0])) < 2e-9
    assert np.max(abs(residual[int(fixed) :, 1])) < 2e-9
    assert np.all(acc[n:, 0] == 0)
    if fixed:
        assert acc[0, 1] == 0


@pytest.mark.parametrize("fixed", [False, True])
def test_normal_pressure_reproduces_fixed_rim_work(fixed):
    z = model.carrier()

    def rhs(t, y):
        r = model.A * np.cosh(t)
        normal = 1 - t * np.tanh(t) / (beats.L * np.tanh(beats.L))
        return (
            y[1],
            (1 - (z * r) ** 2) * y[0],
            model.A * normal * (y[0] ** 2 - y[1] ** 2) / (2 * r * r),
        )

    sol = solve_ivp(
        rhs,
        (0, beats.L),
        (int(not fixed), int(fixed), 0),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
    )
    v, _, force = sol.y[:, -1]
    assert force / v**2 == pytest.approx(stress.breathing(z, fixed), rel=1e-9)


@compiler
def test_balance_frozen_rest_and_reversal():
    rest, code, _, _ = model.evolve(32, False, 0, end=3)
    assert code == 0 and max(abs(rest[:, 1] - model.A)) < 1e-12
    for f in (False, True):
        rows, code, echo, _ = model.evolve(48, f, 0.2, end=4, reverse=True)
        assert code == 0 and echo < 2e-7
        assert rows[-1, 7] < 1e-7 * rows[-1, 6]
        assert rows[-1, 10] < model.A
        assert rows[-1, 10] > model.bound(max(rows[:, 6]))
        assert max(rows[:, 4]) > 0
        assert np.ptp(rows[200:, 6]) == 0


@compiler
def test_interrupt_does_not_fabricate_trajectory():
    rows, code, _, frames = model.evolve(32, False, 12.0, end=4, snapshots=True)
    assert code == -2 and rows[-1, 0] < 4
    assert len(frames) == len(rows)
    assert np.isfinite(frames).all()


@pytest.mark.parametrize("fixed,key", [(False, "N"), (True, "D")])
def test_weak_drive_and_difference_frequencies(fixed, key):
    data = json.loads((model.OUT / "beats.json").read_text())[key]
    shift = np.array([r["peak_shift"] for r in data["checks"]])
    feedback = np.array([r["rim_feedback_norm"] for r in data["checks"]])
    assert shift[:-1] / shift[1:] == pytest.approx([4, 4], rel=0.004)
    assert feedback[:-1] / feedback[1:] == pytest.approx([8, 8], rel=0.004)
    assert data["refined"][-1]["relative_error"] < 0.005
    p, result = beats.predict(fixed, 2048, 16, 0.002)
    assert result["residual_fraction"] < 0.08
    archived = np.loadtxt(model.OUT / f"beats_{key}.csv", delimiter=",")[:, 0]
    assert np.linalg.norm(p[::5] - archived) / np.linalg.norm(archived) < 0.002


def test_refinement_and_stops():
    data = json.loads((model.OUT / "response.json").read_text())
    for parity in ("N", "D"):
        rows = {
            (g["n"], g["refine"], r["level"]): r
            for g in data["results"]
            if g["parity"] == parity
            for r in g["runs"]
        }
        for level in model.LEVELS[:-1]:
            fine = rows[256, 1, level]
            assert fine["last_sample"] == 25 and fine["relative_energy_error"] < 1e-8
            assert fine["minimum_anywhere"] < model.A < fine["max_after_min"]
            assert rows[128, 1, level]["sampled_waist_min"] == pytest.approx(
                rows[128, 2, level]["sampled_waist_min"], abs=1e-7
            )
        assert (
            abs(
                rows[256, 1, 1]["minimum_anywhere"]
                - rows[512, 1, 1]["minimum_anywhere"]
            )
            < 3e-5
        )
        assert rows[256, 1, 0.1]["reversal_error"] < 1e-9
        for n in (128, 256, 512, 1024):
            assert rows[n, 1, 2]["stop"] == "hyperbolicity"
            assert rows[n, 1, 2]["minimum_anywhere"] > model.THIN


@compiler
def test_frozen_work_against_independent_scalar_modes():
    for fixed in (False, True):
        _, w, v = beats.basis(fixed, 4096, 32)
        pair = beats.signal(np.array([2.0, 2.0 + 1e-6, 2.0 - 1e-6]), w) * v[-1]
        work = 0.5 * np.sum((w * pair[0]) ** 2 + ((pair[1] - pair[2]) / 2e-6) ** 2)
        assert model.calibration(fixed) == pytest.approx(work, rel=1e-4)
