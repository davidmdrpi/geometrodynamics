"""Canonical and positive-energy diagnostics through the return beat."""

from copy import deepcopy
from pathlib import Path
import json

import numpy as np
import pytest

from experiments.closure_ledger import vortex_return_probe as probe
from geometrodynamics.waves.vortex_return import Readout, static_actions


@pytest.fixture(scope="module")
def system():
    p, modes = probe.setup()
    trial = probe.ReturnTrial(p, modes, 48, .038)
    return modes, trial.model, Readout(trial.model, modes)


@pytest.mark.parametrize("phase", [0, np.pi/2, .37])
def test_two_independent_launch_projections(system, phase):
    modes, model, meter = system
    J = 1e-5
    y, v = model.launch(modes, J, phase, 1)
    wave, detector, scalar, form, direct, static = meter.measure(y, v)
    assert wave/J == pytest.approx(1, abs=2e-7)
    assert detector/J < 1e-10
    assert scalar > 0 and form >= 0
    assert (scalar+form)/direct == pytest.approx(1, abs=1e-6)
    assert static == pytest.approx(model.packet_terms(y, v).sum()/(2*probe.K*modes.circle))
    assert static_actions(modes, phase, 0)[0] == pytest.approx(1)
    for time in (modes.time, 2*modes.time):
        assert static_actions(modes, phase, time)[1] == pytest.approx(modes.static(J, phase, time)[1])


def test_instantaneous_split_and_drag(system):
    modes, model, meter = system
    y = np.zeros_like(model.modes[0])
    T = modes.basis(model.nodes)
    # A potential-energy minimum at fixed flux has zero scalar sector energy.
    y[7] = T@modes.form
    y[6] = T@(modes.lag@modes.form)
    wave, detector, scalar, form, total, _ = meter.measure(y, 0*y)
    assert wave < 1e-12 and scalar < total*1e-10
    assert detector == pytest.approx(modes.nu/2, rel=2e-6)
    assert form == pytest.approx(total, rel=2e-6)
    y[1] = .12
    y[2] = .02*model.modes[0, 2]
    y[0] = .08
    v = .15*y
    _, detector, scalar, form, total, static = meter.measure(y, v)
    assert scalar > 0 and form > 0
    assert scalar+form == pytest.approx(total, rel=2e-6)
    assert detector == pytest.approx(model.detector(modes, y, v), rel=2e-6)
    assert static/total == pytest.approx(np.exp(-.08), rel=1e-10)


def test_distinguishes_loading_timing_and_retention():
    data = np.zeros((361, 17))
    data[:, 0] = np.arange(361)/160
    data[:, 10:14] = [.1, .8, .2, .8]
    assert probe.summarize(data)["retained"]
    data[300, 10:14] = [.8, .2, .76, .24]
    result = probe.summarize(data)
    assert result["returned"] and not result["nominal"] and not result["retained"]
    data[300, 12:14] = [.4, .6]
    assert not probe.summarize(data)["returned"]
    data[160, 11] = .1
    assert not probe.summarize(data)["loaded"]
    with pytest.raises(ValueError):
        probe.summarize(data[:-1])


@pytest.fixture(scope="module")
def archive():
    folder = Path(probe.__file__).parent/"runs/20261226_vortex_return_probe"
    d = json.loads((folder/"probe.json").read_text())
    for row in d["runs"]+d["diagnostics"]:
        x = np.loadtxt(folder/row["file"], delimiter=",", skiprows=1)
        assert x.shape[1] == 17
        np.testing.assert_allclose(x[:, 12]+x[:, 13], 1)
        assert np.all(np.abs(x[:, 5:10]).max(axis=0) <= np.array(row["errors"])*1.00001)
        if row["stopped"]:
            assert row["summary"] is None and not probe.accurate(row)
        else:
            check = probe.summarize(x)
            for k in ("first", "second", "best", "nominal", "returned", "retained"):
                np.testing.assert_allclose(check[k], row["summary"][k])
    return d


def test_verdict_and_numerical_rejection(archive):
    rows = deepcopy(archive["runs"])
    controls = archive["static"]
    assert probe.judge(rows, controls) == archive["result"]
    with pytest.raises(ValueError):
        probe.judge(rows[:-1], controls)
    r = next(r for r in rows if r["size"] == .01 and r["sign"] == 1)
    assert probe.accurate(r)
    r["errors"][2] = 1.2e-6
    assert not probe.accurate(r)
    assert probe.classify(r, r) == "UNRESOLVED"
    r["errors"][2] = 0.
    r["split_error"] = .006
    assert probe.classify(r, r) == "UNRESOLVED"


def test_refined_opening_and_early_diagnostics(archive):
    folder = Path(probe.__file__).parent/"runs/20261226_vortex_return_probe"
    for phase in (0, 1):
        rows = [r for r in archive["runs"] if r["phase"] == phase and r["size"] == .01]
        contracting = [r for r in rows if r["sign"] == -1]
        assert len(contracting) == 2
        times = []
        for row in contracting:
            assert row["stopped"] and row["early"]["count"] > 0
            assert max(row["early"]["errors"][1:]) < 1e-6
            c = next(c for c in archive["exploratory_tip"] if c["n"] == row["n"])
            continuation = np.loadtxt(folder/c["file"], delimiter=",", skiprows=1)
            original = np.loadtxt(folder/row["file"], delimiter=",", skiprows=1)
            start = original[c["start"]]
            np.testing.assert_allclose(continuation[0, :2], [start[0], np.exp(start[4])])
            assert continuation[-2, 1] < 2 <= continuation[-1, 1]
            assert continuation[-2, 0] < c["double"] <= continuation[-1, 0]
            assert c["errors"][0] < .02 and max(c["errors"][1:5]) < 1e-6
            assert c["errors"][5] < .005
            times.append(c["double"])
        assert abs(times[0]-times[1]) < .001
