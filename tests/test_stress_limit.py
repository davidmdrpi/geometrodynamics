"""Local causality, independent energy, rejected stages and resolution checks."""

import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import stress_limit as sl

q = sl.q
compiler = pytest.mark.skipif(
    shutil.which("g++") is None, reason="angular solver needs g++"
)


def archive():
    return json.loads((sl.OUT / "stress.json").read_text())


def test_root_cones_and_energy():
    rng = np.random.default_rng(410)
    for _ in range(100):
        r = rng.uniform(0.3, 1)
        a, b = rng.normal(size=(2, 2))
        u, w = rng.uniform(-0.55, 0.55, 2)
        h = 1 + a @ a
        d = np.sqrt(h - u * u)
        dr = np.r_[u, a]
        dv = np.r_[w, b]
        metric = np.diag([-1.0, 1, 1]) + np.outer(dr, dr)
        inv = np.linalg.inv(metric)
        v = inv @ dv
        x = dv @ v
        f = np.sqrt(1 + x)
        normal = f * inv - np.outer(v, v) / f
        scalar = inv / f - np.outer(v, v) / f**3
        extended = metric + np.outer(dv, dv)
        assert normal == pytest.approx(f * np.linalg.inv(extended))
        assert normal == pytest.approx(f * f * scalar)

        # Direct Legendre transform of the extended determinant.
        def lag(t, dr=dr, dv=dv, r=r):
            delta = np.array([t, 1, 1])
            ext = np.diag([-1.0, 1, 1]) + np.outer(delta, delta) * (
                np.outer(dr, dr) + np.outer(dv, dv)
            )
            return -r * np.sqrt(-np.linalg.det(ext))

        energy = lag(1 + 1e-20j).imag / 1e-20 - lag(1)
        spatial = b @ b - (a @ b) ** 2 / h
        assert energy == pytest.approx(r * h * (1 + spatial) / (d * f))
        assert energy >= r * np.sqrt(h)


def test_signed_events_and_grid_dependence():
    data = archive()
    assert len(data["registered"]) == len(list(sl.jobs())) == 48
    assert len(data["follow_up"]) == len(list(sl.follow_up()))
    for row in data["registered"] + data["follow_up"]:
        hit = row["rejected"]
        if hit is None:
            assert row["stop"] == "complete" and row["end"] == 25
            continue
        # Reconstruct the invariant from the actual rejected local state.
        dr = np.array([hit["U"], hit["r_Z"], hit["r_phi_over_r"]])
        dv = np.array([hit["W"], hit["Phi_Z"], hit["Phi_phi_over_r"]])
        metric = np.diag([-1.0, 1, 1]) + np.outer(dr, dr)
        assert hit["time"] >= row["end"]
        assert hit["d2"] == pytest.approx(-np.linalg.det(metric))
        assert hit["d2"] > 0 and hit["r"] > 0
        assert hit["X"] == pytest.approx(dv @ np.linalg.solve(metric, dv))
        if row["law"] == "root":
            assert hit["X"] <= -1 and row["stop"] == "domain"
        else:
            assert abs(hit["X"]) >= 2 and row["stop"] == "normal"
            if row["modes"] == 5:
                assert hit["Z_over_h"] == hit["degrees"] == 0
                assert (hit["X"] > 0) == (row["sector"] == "D")
            assert row["audit_first_failure"] is None


@pytest.mark.parametrize("fixed", [False, True])
@compiler
def test_weak_limit_and_echo(fixed):
    check = sl.weak(fixed)
    for key, factor in (("quadrupole_difference", 16), ("rim_difference", 8)):
        values = np.array([x[key] for x in check])
        assert values[:-1] / values[1:] == pytest.approx([factor, factor], rel=0.005)
    wave, code, echo = q.evolve(
        32, fixed, 0.1, end=3, root=True, reverse=True, refine=2
    )
    assert code == 0 and echo < 1e-6
    assert wave[-1, 14] / wave[-1, 13] < 1e-6


@compiler
def test_replay_stop_and_fine_grid_audit():
    wave, code, event, trace = sl.trial((64, 2, 4, 1, 2, True, False))
    assert code == -2 and event[2] >= 2 and event[4] == 0
    assert wave[-1, 0] == pytest.approx(2.53)
    assert sl.audit(False, trace) == len(trace)
    assert np.all(trace[:, 0] <= trace[:, 3] + 1e-12)
    trace[10, 3] = -1.1
    assert sl.audit(True, trace) == 10
    trace[4, 5] = 1
    assert sl.audit(False, trace) == 4


def test_paired_windows_and_refinement():
    data = archive()
    rows = data["registered"]
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        assert a["force"] == b["force"]
        assert (
            a["shared"]["through"] == b["shared"]["through"] == min(a["end"], b["end"])
        )
        assert a["law"] == "root" and b["law"] == "canonical"
    for sector in ("N", "D"):

        def match(r, sector=sector):
            return (
                r["n"],
                r["modes"],
                r["panels"],
                r["level"],
                r["sector"],
                r["law"],
            ) == (64, 5, 10, 1, sector, "root")

        runs = {r["refine"]: r for r in rows + data["follow_up"] if match(r)}
        assert runs[1]["stop"] == "domain"
        assert runs[8]["stop"] == "complete"
        assert runs[8]["audit_first_failure"] is None


def test_small_work_error_can_hide_angular_failure():
    # Check the independent denser samples against the registered guard and JSON.
    r = next(
        row
        for row in archive()["follow_up"]
        if row["n"] == 128 and row["refine"] == 8 and row["sector"] == "N"
    )
    trace = np.loadtxt(sl.OUT / "N_root_8.csv", delimiter=",")
    assert min(trace[:, 4]) > -1
    assert max(trace[:, 3]) / trace[-1, 2] < 5e-6
    bad = np.flatnonzero(trace[:, 7] <= -1)
    assert trace[bad[0], 0] == r["audit_first_failure"] == 16.86
    assert min(trace[: bad[0], 1]) == pytest.approx(r["minimum_before_audit_failure"])
