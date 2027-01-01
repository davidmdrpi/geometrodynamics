import numpy as np
import pytest

from experiments.core_screen import score, sigma, gravity, boundary
from geometrodynamics.bulk.lovelock_core import Core


def test_replay():
    data = score.read()
    result = score.score(data)
    assert result["G1"]
    for row in result["sigma"]:
        assert row["S1"] and .90 < row["retained"] < .92
        assert np.all(np.array(row["signs"]) == 1)
    for record in data["boundary"]:
        z = record["fine"]
        assert z["slope"] < 0 and z["rate"] < 0 and z["null"] > 0
        assert z["event"] == ("scalar_gradient" if record["grid"] == 96
                              else "sphere gradient (angular)")


def test_rerun_radial_and_angular():
    p, _ = gravity.opening.setup()
    for i in (1, 7):
        d, a = list(gravity.cases())[i]
        model, y = Core.project(p, d, a)
        run = gravity.run(model, y, False)
        edge = boundary.locate(model, y, False)
        data = score.read()
        assert run["radius"] == pytest.approx(data["gravity"][i]["fine"]["radius"], rel=1e-7)
        ref = next(r for r in data["boundary"] if r["grid"] == d["grid"] and r["alpha"] == a)
        assert edge["radius"] == pytest.approx(ref["fine"]["radius"], rel=1e-7)


def test_polar_laplacian_and_blend():
    x = np.arange(101)*.002
    f, df = sigma.taper(x)
    assert np.all(f[x <= .05] == 1) and np.all(f[x >= .10] == 0)
    assert np.all(df <= 0) and df[0] == df[-1] == 0
    grad, lap = sigma.derivative(np.array([x*x+x**4]), .002)
    np.testing.assert_allclose(grad[0, :-2], (2*x+4*x**3)[:-2], atol=1e-12)
    assert lap[0, 0] == pytest.approx(4)
    np.testing.assert_allclose(lap[0, 1:-2], (2+12*x*x)[1:-2], atol=2e-10)


@pytest.mark.parametrize("key", ["early", "quadratic", "actual", "max_error", "radius",
                                  "event", "last_c2", "alpha"])
def test_bad_record(key):
    data = score.read()
    if key in ("early", "quadratic", "actual"):
        data["sigma"][0]["rows"][-1][key] = [1.]*3 if key == "quadratic" else 1.
    elif key == "event":
        data["boundary"][0]["fine"]["event"] = "invalid"
    elif key == "alpha":
        data["gravity"][1][key] = 1.
    else:
        data["gravity"][1]["fine"][key] = [0.]*3 if key == "last_c2" else 1.
    with pytest.raises(ValueError):
        score.score(data)


def test_predictions_can_fail():
    data = score.read()
    for level in ("base", "fine"):
        data["gravity"][1][level].update(stop="turn", rate=0.)
    for record in data["sigma"][:4]:
        row = record["rows"][-1]
        row["excess"][0] = .6*row["actual"]
    answer = score.score(data)
    assert not answer["G1"] and not answer["sigma"][0]["S1"]
