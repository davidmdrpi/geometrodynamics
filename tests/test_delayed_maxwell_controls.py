"""Launch data, optical reconstruction, ledger peaks and single archive gates."""
import json

import numpy as np
import pytest

from experiments.delayed_maxwell import background as bg, meridian, ports, score


def archive(kind):
    return json.loads((score.HERE/f"{kind}.json").read_text())


def test_launch_is_normalized_and_moves_inward():
    p, coord = ports.ex.space()
    length = np.pi/(2*coord.speed)
    line, x, ix, cuts = meridian.periodic(80, 192, length)
    f = ports.optical(None, "static", 384, x)
    g = p["fields"](coord.ell(x*coord.speed))
    np.testing.assert_allclose(f[7, 0], np.log(g["N"]/g["R"]), atol=1e-14)
    assert not f[:, 1].any()
    grid, mass, k = line
    z = meridian.initial(line, f[0, 0, ix])
    u, v = z[0, :, ::2]+1j*z[0, :, 1::2], z[1, :, ::2]+1j*z[1, :, 1::2]
    w = np.sqrt(16512)*ports.ex.reference()[2]/ports.ex.Q
    pot = 16512*np.exp(2*f[0, 0, ix])
    for i, c in enumerate((.50, .85)):
        energy = .5*np.sum(np.conj(u[:, i])*(k@u[:, i])
                           + mass*(abs(v[:, i])**2+pot*abs(u[:, i])**2)).real
        assert energy == pytest.approx(1, abs=1e-12)
        on = abs(grid-c) < .2
        assert not u[~on, i].any() and not v[~on, i].any()
        shape = abs(u[on, i])/abs(u[:, i]).max()
        np.testing.assert_allclose(shape, np.cos(np.pi*(grid[on]-c)/.4)**4, atol=2e-3)
        near = np.flatnonzero(abs(grid-c) < .05)
        kx = np.sqrt(w*w-pot[near])
        turn = np.angle(u[near[1:], i]/u[near[:-1], i])/np.diff(grid[near])
        np.testing.assert_allclose(turn, -(kx[1:]+kx[:-1])/2, rtol=1e-4)
        envelope = v[near, i]/u[near, i]
        expected = -4*np.pi/.4*np.tan(np.pi*(grid[near]-c)/.4)*kx/w
        np.testing.assert_allclose(envelope, expected-1j*w, atol=1e-6*w)


def test_optical_modes(monkeypatch):
    rng = np.random.default_rng(2)
    modes = 1e-3*rng.normal(size=(8001, 2, 5))
    monkeypatch.setattr(ports.bg, "load", lambda *a: (None, modes))
    x = np.linspace(0, .3, 7)
    base = ports.optical(None, "static", 5, x)
    got = ports.optical(None, "plus", 5, x)
    basis = np.cos(2*ports.ex.space()[1].speed*np.outer(np.arange(5), x))
    np.testing.assert_allclose(got[11, 0]-base[11, 0], modes[11, 0]@basis, atol=1e-13)
    np.testing.assert_allclose(got[11, 1], modes[11, 1]@basis, atol=1e-13)


def test_ledger_keeps_the_worst_sample():
    rec = np.zeros((8001, 9, 2))
    rec[:, 4] = 1.
    rec[4000, 7] = rec[4000, 8] = .2        # work alone keeps the collar balanced
    rec[8000, 1], rec[8000, 5] = .3, .3
    row = meridian.metrics(rec)
    assert max(row["global_error"]+row["collar_error"]) < 1e-12
    assert row["samples"][0][2][0] == .3 and row["samples"][1][0][6] == .2
    rec[123, 4, 1] += .01
    rec[321, 8, 0] += .02
    row = meridian.metrics(rec)
    np.testing.assert_allclose(row["global_error"], [0, .01], atol=1e-12)
    np.testing.assert_allclose(row["collar_error"], [.02, 0], atol=1e-12)


def test_flux_sign_uses_both_quadratures():
    line, x, ix, cuts = meridian.periodic(12, 16, 1.7)
    y = line[0]+.30
    z = np.zeros((2, len(y), 4))
    for j, wave in enumerate((np.cos, np.sin)):
        d = (lambda a: -np.sin(a)) if j == 0 else np.cos
        z[0, :, j] = np.exp(-200*y*y)*wave(60*y)
        z[1, :, j] = np.exp(-200*y*y)*(-400*y*wave(60*y)+60*d(60*y))
    f = np.zeros((101, 2, len(x)))
    f[:, 0] = -40.
    rec = ports.evolve(line, f, ix, 2, closed=(*cuts, z))
    assert rec[-1, 1, 0] > .4*rec[0, 4, 0] and rec[-1, 5, 0] < 1e-3*rec[-1, 1, 0]
    z[0, 0, 0] = np.nan
    with pytest.raises(ArithmeticError):
        ports.evolve(line, f, ix, 2, closed=(*cuts, z))


def test_background_gates():
    row = dict(case="plus", X=100, sign=1, n=384, equal=True, reserve=.4, flux=0.,
               energy=100*bg.WEAK, trace=np.zeros((1601, 6)))
    row["trace"][:, 0] = np.arange(1601)/200
    assert bg.gates(row)
    bad = row["trace"].copy()
    bad[9, 4] = 2e-6
    for change in (dict(equal=False), dict(reserve=0.), dict(flux=1e-9), dict(trace=bad),
                   dict(energy=100.01*bg.WEAK)):
        assert not bg.gates(dict(row, **change))


def test_decisions():
    assert score.above(.3, .5, .4) is None and score.above(.39, .41, .1) is True
    assert score.above(.401, .4005, .4) is None
    assert score.above(.40101, .401, .4) is True
    assert score.above(.5, .53, .4, ratio=True) is None
    y = np.full(25, 1e-5)
    assert score.predict(y, np.arange(25.)[:, None], np.arange(25)) is None
    out = score.port_score(archive("ports"))["deadline"]
    assert out["models"][1]["with_clock"]["ratio"] == pytest.approx(.7439, abs=1e-4)
    assert out["share_shift"][4] == pytest.approx(.002365, abs=1e-6)


@pytest.mark.parametrize("change,match", [
    (lambda d: d["rows"]["plus"][1]["peak"].__setitem__(3, 6e-5), "port imbalance"),
    (lambda d: d["rows"]["minus"][1]["original"].__setitem__(1, .5), "original control"),
    (lambda d: d["rows"]["plus"][1]["age"][2].__setitem__(0, 1+1e-7), "port budget"),
    (lambda d: d["background"]["plus"]["grids"][1]["maxima"].__setitem__(0, 2e-6), "background")])
def test_port_gates(change, match):
    data = archive("ports")
    change(data)
    with pytest.raises(ValueError, match=match):
        score.port_score(data)


def shift(data, name, amount, grids=(0, 1), column=0):
    """Move energy between net left and right output at every readout."""
    for g in grids:
        for c in data["rows"][name][g]["samples"]:
            for t in c:
                t[column] += amount
                t[1] -= amount


def test_meridian_gates():
    data = archive("ring")
    data["rows"]["plus"][1]["global_error"][0] = 2e-4
    with pytest.raises(ValueError, match="imbalance"):
        score.ring_score(data)
    data = archive("ring")
    shift(data, "plus", .001, (1,))
    with pytest.raises(ValueError, match="refinement"):
        score.ring_score(data)
    data = archive("ring")
    shift(data, "plus", .0004, (1,))       # contrast below five times its grid change
    assert not np.any(score.ring_score(data)["signs"])
    assert score.ring_score(data)["resolved_at_four"] is None
    data = archive("ring")
    for g in (0, 1):
        for i in (2, 6):
            data["rows"]["static"][g]["samples"][0][0][i] = 1e-9
    with pytest.raises(ValueError, match="budget"):
        score.ring_score(data)
    data = archive("ring")
    for pair in data["rows"].values():
        for r in pair:
            r["length"] = 1.3
    with pytest.raises(ValueError, match="long path"):
        score.ring_score(data)


def test_reverse_flow_reduces_the_net_and_needs_one_percent():
    data = archive("ring")
    for name in ("plus", "minus"):
        for r in data["rows"][name]:
            for c in r["samples"]:
                c[2][0] += .005
                c[2][4] += .005
    out, old = score.ring_score(data), score.ring_score(archive("ring"))
    np.testing.assert_allclose(out["net"], old["net"], atol=1e-14)
    assert out["reverse_at_eight"] is False
    data["rows"]["plus"][1]["samples"][0][1][4] = .1
    data["rows"]["plus"][1]["samples"][0][1][0] += .1
    with pytest.raises(ValueError, match="budget"):
        score.ring_score(data)


def test_exterior_travel_counts_both_faces():
    t = meridian.static_travel(4096)
    assert t["exterior"] == pytest.approx(8.6414, abs=2e-3)


def test_known_energy_reduction():
    data = archive("ports")
    for g in (0, 1):
        p, up, low = [np.array(data["rows"][k][g]["deadline"])[:, 1]
                      for k in ("plus", "raised", "lower")]
        recovered = score.fit([p, low, up, low])
        assert recovered["forward"]["ratio"] == pytest.approx(.0111, abs=.00001)
        assert recovered["with_clock"]["ratio"] == pytest.approx(.00538, abs=.00001)
