"""Positions, work terms, limits and gates that the first tests leave open."""
import json
from fractions import Fraction as Q

import numpy as np
import pytest

from experiments.maxwell_returns import run, score, solver


def archive(name="returns.json"):
    return json.loads((score.HERE/name).read_text())


def test_each_current_is_read_at_its_own_place():
    """Two interfering modes give different currents at the four positions."""
    n, period, frames = 512, 5., 50
    x, _ = solver.samples(n, period)
    v = np.zeros((frames+1, 2, n//4+1))
    v[:, 0] = 1600.
    k = 2*np.pi*np.array([14, 9])/period
    w = np.sqrt(k*k+1600)
    amp = np.array([1., .6])
    z = np.zeros((2, 4, n))
    mode = amp[:, None]*np.exp(-1j*np.outer(k, x))
    u, rate = mode.sum(axis=0), (-1j*w[:, None]*mode).sum(axis=0)
    z[0], z[1] = [[a.real, a.imag]*2 for a in (u, rate)]
    rec = solver.evolve(period, v, z)[:, 0]
    nodes, weights = np.polynomial.legendre.leggauss(40)
    t = .0005*frames*(1+nodes)

    def fields(y, s):
        wave = amp[:, None]*np.exp(-1j*(np.outer(k, np.ones_like(s))*y+np.outer(w, s)))
        return wave.sum(0), (-1j*w[:, None]*wave).sum(0), (-1j*k[:, None]*wave).sum(0)

    for y, power, charge in ((-.30, 4, 9), (.30, 7, None), (0., 8, 10), (-period/2, None, 11)):
        f, ft, fx = fields(y, t)
        if power:
            net = {4: rec[-1, 4]-rec[-1, 6], 7: rec[-1, 7]-rec[-1, 5], 8: rec[-1, 8]}[power]
            np.testing.assert_allclose(net, .0005*frames*weights@(ft.conj()*fx).real,
                                       rtol=1e-9)
        if charge:
            np.testing.assert_allclose(rec[-1, charge], -.0005*frames*weights@(f.conj()*fx).imag,
                                       rtol=1e-9)
    np.testing.assert_allclose(rec[:, 2]-rec[0, 2], rec[:, 10]-rec[:, 11], atol=1e-9)
    assert abs(rec[-1, 2]-rec[-1, 1]/2) > .01


def test_work_follows_the_interpolated_potential():
    """Random nodal values make all three terms of each cubic contribute to the work."""
    n, period, rng = 128, 6., np.random.default_rng(5)
    medium = np.empty((201, 2, n//4+1))
    medium[:, 0] = 100+50*rng.random((201, 1))
    medium[:, 1] = 2e5*(rng.random((201, 1))-.5)
    z = np.zeros((2, 4, n))
    z[0, 0], z[1, 1], z[0, 2] = 1., 10., 1.
    rec = solver.evolve(period, medium, z)
    gain = rec[:, :, 0]-rec[0, :, 0]
    np.testing.assert_allclose(gain, rec[:, :, 3], atol=2e-4*abs(gain).max())


def test_launch_data_match_the_first_potential():
    n = 6144
    base = run.potential(np.zeros((1, 2, 4)), n)
    x, index = solver.samples(n, run.PERIOD)
    z = solver.launch(run.PERIOD, n, base[0, 0])
    V = base[0, 0, index]
    k = 2*np.pi*np.fft.fftfreq(n, run.PERIOD/n)
    for a in (0, 2):
        u, rate = z[:, a]+1j*z[:, a+1]
        grad = np.fft.ifft(1j*k*np.fft.fft(u))
        energy = .5*run.PERIOD/n*np.sum(abs(rate)**2+abs(grad)**2+V*abs(u)**2)
        assert energy == pytest.approx(1, abs=1e-8)
        assert np.sum(x*abs(u)**2)/np.sum(abs(u)**2) == pytest.approx((.50, .85)[a//2], abs=.01)


def test_report_table_and_energy_controls():
    result = score.summarize(archive())
    main = [score.TIMES.index(k) for k in score.MAIN]
    shifts = 100*np.array([r["shifts"] for r in result["results"]])[:, main]
    np.testing.assert_allclose(shifts[..., 0], [[.02162, .72760, .84274], [.05679, .06320, -.19396]],
                               atol=6e-6)
    np.testing.assert_allclose(shifts[:, 2, 1:], [[1.40622, .82132, 1.41087, .54456],
                                                  [-.12391, -.15440, -.13363, .32012]], atol=6e-6)
    for key, table in (
            ("raised", [[-.03578, -.62787, -1.24211], [.01153, -.24703, -.56511]]),
            ("lower", [[.03462, .63222, 1.22841], [-.01153, .24503, 1.54588]])):
        row = 100*np.array(result["energy_control"][key])[:, main]
        np.testing.assert_allclose(row, table, atol=6e-6)
    np.testing.assert_allclose(100*np.array(result["energy_control"]["centered"])[:, main],
                               [[-.03520, -.63004, -1.23526], [.01153, -.24603, -1.05549]], atol=1e-5)
    for case, shift in zip(result["results"], shifts):
        a = shift[0]
        for window, b in zip(case["windows"], shift[1:]):
            for j, key in enumerate(score.OBS):
                out = window["transport"][key]
                assert 100*out["increment"] == pytest.approx(b[j]-a[j], abs=1e-9)
                assert 100*out["first"] == pytest.approx(shift[0][j], abs=1e-12)
            a = b


@pytest.mark.parametrize("name", ["minus", "raised", "lower"])
def test_energy_changes_get_the_same_final_classes_as_the_phase(name):
    data = archive()
    score.summarize(data)
    a, b = (score.validate_case(data, k) for k in ("plus", name))
    change = (score.observations(b[0])-score.observations(a[0]))[..., 0]
    noise = (a[1]+b[1])[..., 0]
    i, j, k = [score.TIMES.index(t) for t in score.MAIN]
    for c, expected in enumerate(("amplified", "reversed")):
        y, err = change[:, c], noise[c]
        for start, end in ((i, j), (j, k)):
            inward = [(r[0][:, c, end, 6:8]-r[0][:, c, start, 6:8]).sum(axis=1) for r in (a, b)]
            errors = [r[1][c, end, 0]+r[1][c, start, 0] for r in (a, b)]
            assert score.encounter(inward, errors)
        first = "amplified" if c == 0 else ("preserved" if name == "minus" else "reversed")
        assert score.classify(y[:, j], y[:, i], err[j], err[i]) == first
        assert score.classify(y[:, k], y[:, i], err[k], err[i]) == expected
    sign = np.sign(change[1, 0, i])
    grows = [score.compare(sign*change[:, 0, q], sign*change[:, 0, p], noise[0, q], noise[0, p], 1.25)
             for p, q in ((i, j), (j, k))]
    assert grows == [True, name != "minus"]


def test_first_crossing_gate():
    """A mislabeled energy control must not pass as the other phase."""
    data = archive()
    data["rows"]["minus"] = [dict(r, name="minus") for r in data["rows"]["raised"]]
    with pytest.raises(ValueError, match="first crossing replay"):
        score.summarize(data)


@pytest.mark.parametrize("change, message", [
    (lambda c: c["samples"][0][5].__setitem__(5, .1), "invalid ledger"),
    (lambda c: c["peaks"][0][6].__setitem__(0, 0.), "conservation"),
    (lambda c: c["samples"][0][6].__setitem__(3, c["samples"][0][6][3]+.01), "conservation"),
])
def test_ledger_gates(change, message):
    data = archive()
    change(data["rows"]["plus"][1])
    with pytest.raises(ValueError, match=message):
        score.summarize(data)


def test_history_gates():
    data = archive()
    data["background"]["plus"]["grids"][1]["failed_sample"] = [20., 0, 0, 1, 0, 0]
    with pytest.raises(ValueError, match="unexpected failed"):
        score.summarize(data)
    data = archive()
    for g in data["background"]["lower"]["grids"]:
        g["refine"] = False
    with pytest.raises(ValueError, match="unmatched"):
        score.summarize(data)
    data = archive("rk4.json")
    data["background"]["plus"]["grids"][0]["failed_sample"][3:] = [0., 0., 0.]
    with pytest.raises(ValueError, match="missing failed"):
        score.summarize(data)


def test_tip_limits_follow_from_the_two_signed_rates():
    from experiments.closure_ledger import vortex_continuation_probe as probe
    from geometrodynamics.bulk import vortex_continuation as cont, vortex_tip as tip
    path = probe.ROOT/"runs/20261227_vortex_continuation_probe/probe.json"
    for case, row in enumerate(json.loads(path.read_text())["local"]):
        data = row["data"]
        a, b = (-Q(data["velocities"][i][0]) for i in (1, 2))
        gain, err = cont.potentials(case, True)[0]/2, 4*Q(1, 10**12)
        ends = [(a-err)/(2*(a-err)+3*(b+err)),
                (a+gain+err)/(2*(a+gain+err)+3*(b-gain-err))]
        result = tip.bounds(data, case)
        assert list(result["transverse"]) == ends
        assert [2*q+3*p for q, p in zip(ends, reversed(result["sphere"]))] == [1, 1]
        q = (2*a+3*b)**-1*a
        assert ends[0] < q < ends[1]
