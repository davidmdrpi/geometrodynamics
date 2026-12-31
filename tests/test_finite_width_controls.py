"""Regression checks proposed in review of #463."""
import json
from pathlib import Path

import numpy as np
import pytest

from experiments.finite_width import experiment as ex, maxwell as mw, score


def archived():
    root = Path(ex.__file__).parent
    return {k: json.loads((root/f"{k}.json").read_text()) for k in ex.CASES}


@pytest.mark.parametrize("load", [.6, 1.7])
def test_energy_balance_with_other_loads(load):
    line = mw.mesh(12)
    z = np.zeros((901, 2, len(line[0])))
    z[:, 0] = np.log(np.sqrt(50.))
    row, = mw.solve(line, z, [mw.Pulse(1, .4, load)], 10.5, 4)
    assert .05 < row["T"] < .95 and row["peak"] < 1e-7


def fake(monkeypatch, error=0.):
    seen = {}

    def evolve(m, sign, times, steps):
        rng = np.random.default_rng(5)
        seen["state"] = state = 1e-6*rng.normal(size=(2, 8, m.n))
        seen["steps"], seen["drag"] = steps, m.drag.max()
        for t in times:
            m.observe(state, t)

    monkeypatch.setitem(ex.STEPS, 32, 3)
    monkeypatch.setattr(ex.Capture, "evolve", evolve)
    monkeypatch.setattr(ex.Capture.__base__, "observe", lambda m, z, t: (0., error*(t < 2), 0.))
    return seen


def test_background_is_log_n_over_r_and_its_rate(monkeypatch):
    from geometrodynamics.waves.vortex_energy import change

    seen = fake(monkeypatch)
    x = np.linspace(-.3, .3, 41)
    f, _, meta = ex.background("plus", 32, x)
    q, v = change(seen["state"], -1)
    basis = np.cos(2*ex.space()[1].speed*np.outer(x, np.arange(32)))
    np.testing.assert_allclose(f[5, 0]-ex.reference()[0](abs(x)), basis@(q[0]-q[2]), atol=1e-14)
    np.testing.assert_allclose(f[5, 1], basis@(v[0]-v[2]), atol=1e-14)
    assert seen["steps"] == 3 and seen["drag"] > 1 and meta["matched"]


def test_unresolved_background_is_refused(monkeypatch):
    fake(monkeypatch, 1.1e-6)
    with pytest.raises(ValueError, match="unresolved"):
        ex.background("plus", 32, np.linspace(-.3, .3, 5))


def test_archive_gates():
    data = archived()
    meta = data["plus"]["fine"]["background"]
    for key, value in (("matched", False), ("flux", 1e-9), ("energy", meta["energy"]*(1+1e-7))):
        assert not score.valid_launch("plus", dict(meta, **{key: value}))
    wave = data["plus"]["fine"]["waves"][2]
    assert score.valid_wave(wave)
    assert not score.valid_wave(dict(wave, incoming=1+1e-7, peak=1e-6))
    data["plus"]["fine"]["cells"] = 119
    with pytest.raises(ValueError, match="wrong grid"):
        score.summarize(data)


@pytest.mark.parametrize("key,change", [("T", 2e-6), ("W", 1e-9)])
def test_free_line_gate(key, change):
    data = archived()
    f = data["static"]["free"]
    f[key] += change
    f["E" if key == "W" else "R"] += change if key == "W" else -change
    f["R"] = max(f["R"], 0.)
    f["peak"] = 1e-5
    f["S"] = f["T"]/(f["T"]+f["R"])
    with pytest.raises(ValueError, match="failed free"):
        score.summarize(data)


def test_verdicts_and_margins():
    data = archived()
    out = score.summarize(data)
    assert (out["P1"], out["P2"], out["P3"]) == (True, True, False)

    def rows(coarse, fine):
        return [dict(T=t, S=t, peak=1e-9) for t in (coarse, fine)]
    base = rows(.5, .5)
    assert score.contrast(base, rows(.485, .485), base)["small"] is False
    assert score.contrast(base, rows(.499, .499), rows(.5005, .502))["extra_larger"] is None
    for name in ("minus",):
        for g in ("coarse", "fine"):
            w = data[name][g]["waves"][0]
            w["T"] += .02
            w["R"] -= .02
            w["S"] = w["T"]/(w["T"]+w["R"])
    assert score.summarize(data)["P1"] is False
