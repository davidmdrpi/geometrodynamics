"""Round vortex controls, independent constraint and archived screening decisions."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import vortex_push_probe as probe


@pytest.fixture(scope="module")
def model():
    return probe.Vortex(probe.background(.52), 48)


def test_static_vortex_and_reference(model):
    zero = np.zeros_like(model.modes[0])
    assert model.energy(zero, zero) == 0
    assert not np.any(model.rhs(zero, zero))
    assert not np.any(model.residual(zero, zero))
    assert max(abs(np.array(model.p["errors"]))) < 1e-7
    np.testing.assert_allclose(model.freq, [.02730983, .0599279], rtol=.0001)
    row = probe.signs(model)
    assert row["kinetic"][0] < 0 < row["kinetic"][1]
    assert abs(row["cross"]) < 1e-7
    np.testing.assert_allclose(row["kinetic"], row["spatial"], rtol=.0001)


def test_vortex_wave_equation(model):
    m = model
    y, v = m.initial(.00064)
    y[5] += .003*(1-m.nodes**2)**2
    v[5] -= .001
    j, jx, jt = m.increments(y, v)
    z = y[5]
    jxx = m.W*(m.D2[5]@z+2*m.w*(m.D[5]@z)+m.wxx*z)
    gp = m.g+j
    dU = probe.static.potential(gp, m.p["vev"], m.p["mass"])[1]
    expected = (jxx+(m.w+3*m.r)*jx+(m.D[1]@(y[1]+3*y[2]))*(m.gx+jx)
                -(v[1]+3*v[2])*jt-m.N**2*(np.exp(2*y[0])*dU-m.dU)
                - m.wind*(np.exp(2*(y[0]-y[1]))*gp-m.g))
    np.testing.assert_allclose(m.rhs(y, v)[5]*m.W, expected, atol=2e-12)


def test_integrated_constraint_with_independent_scalar_data(model):
    m = model
    y, v = m.initial(.001)
    assert max(m.residual(y, v)) < 1e-11
    assert abs(m.energy(y, v)/m.energies(y, v)[0]) < 1e-8
    assert abs(np.expm1(m.eq[1]@y[1])-np.expm1(.002)) < 1e-14
    # Excite vortex gradients, winding, potential and velocity independently.
    y[5] += .01*(1-m.nodes)**2
    v[5] -= .015
    C, M = m.rhs(y, v, True)
    direct = -2*m.integral@(np.exp(y[1]+3*y[2]-y[0])*C)
    assert abs(direct) > 1e-7
    assert m.energy(y, v) == pytest.approx(direct, rel=1e-5)
    assert np.max(abs(M)) > 1e-9
    np.testing.assert_allclose(M, -m.rhs(y, -v, True)[1])
    np.testing.assert_array_equal(m.rhs(y, v), m.rhs(y, -v))


def test_free_steps(model):
    s = probe.Screen(model.p, 44)
    r = s.run(.00002, 1, 72, periods=.1)
    assert r["resolved"] and not r["doubled"]
    assert r["periods"] == pytest.approx(.1)
    assert abs(r["trace"][-1][3]-r["trace"][0][3]) > 1e-6
    np.testing.assert_allclose(r["final"], [1, 1], atol=.002)


@pytest.fixture(scope="module")
def archive():
    folder = Path(probe.__file__).parent/"runs"/"20261226_vortex_push_probe"
    data = json.loads((folder/"probe.json").read_text())
    for row in data["runs"]+data["controls"]+data["retries"]:
        trace = np.loadtxt(folder/row["file"], skiprows=1, delimiter=",")
        np.testing.assert_allclose(trace[-1, 1:3], row["final"])
        assert max(abs(trace[:, 4])) == pytest.approx(row["errors"][4])
    return data


def test_registered_result_and_failure_paths(archive):
    linear, rows, p = archive["linear"], deepcopy(archive["runs"]), archive["resonance"]
    result = probe.judge(linear, rows, p)
    assert result == archive["result"]
    assert result["fixed"]["high"] is None
    assert result["fixed"]["unresolved"] == .01024
    assert result["fixed"]["low"] == .00512
    assert result["resonant"]["confirmed"]
    assert result["resonant"]["high"] == pytest.approx(.00160)
    with pytest.raises(ValueError, match="missing"):
        probe.judge(linear, rows[:-1], p)
    bad = deepcopy(linear)
    bad[0]["grids"][0]["kinetic"][0] *= -1
    assert probe.judge(bad, rows, p)["verdict_class"] == "PREDICTION_FAILED"
    rows[-1]["errors"][4] = .021
    assert probe.judge(linear, rows, p)["verdict_class"] == "UNRESOLVED"


def test_resonant_prediction_from_two_force_projections(archive):
    for row in archive["coupling"]:
        a, b = row["rates"]
        assert a == pytest.approx(b, rel=.0001)
        if row["kind"] == "vortex":
            assert .00128 < row["predicted_d"][0] < .0016
        else:
            assert a == pytest.approx(131.70656, rel=.0001)
