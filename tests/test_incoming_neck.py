"""Incoming data, independent evolution identities and registered verdicts."""
import json
from pathlib import Path

import numpy as np
import pytest

from experiments.incoming_neck import probe
from experiments.incoming_neck.evolve import Waves
from experiments.incoming_neck.launch import K, MU, Launch
from geometrodynamics.waves.vortex_energy import apply, change

HERE = Path(probe.__file__).parent


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


@pytest.mark.parametrize("h", [True, False])
def test_common_initial_stress_and_flux(h):
    l = Launch(coupled=h)
    x = np.linspace(.001, l.X, 8192)
    a, v = l.data(x, 1)
    b, w = l.data(x, -1)
    assert not a[:, x <= .15].any() and not v[:, x <= .15].any()
    assert not a[7].any() and not a[:4].any()
    np.testing.assert_array_equal(a, b)
    np.testing.assert_array_equal(v[:7], w[:7])
    np.testing.assert_array_equal(v[7], -w[7])
    f = l.p["fields"](l.coord.ell(x*l.coord.speed))
    N, W, R = f['N'], f['W'], f['R']
    px = -.004*20*((x-.45)/.30)*np.maximum(0., 1-((x-.45)/.30)**2)**9
    np.testing.assert_allclose(v[6], px, atol=1e-15)
    np.testing.assert_allclose(v[7], l.p["mass_vector"]*R**3*px, atol=1e-15)
    twice = K*(N**2*(MU+(l.h/R**3)**2)*a[6]**2+px**2+v[6]**2
               +(v[7]/l.p["mass_vector"]/R**3)**2)
    B = N*f["B"]
    delta = l.potential(x, 1)/W
    np.testing.assert_allclose(2*B*delta+delta**2+twice,
                               2*v[2]*(4*v[0]+6*v[2]), atol=1.e-9)
    assert abs(l.residual) < 1.e-16 and abs(l.potential(l.X)) < 1.e-16
    assert 0 < l.withdrawal < .001*l.period and .6 < l.inward/l.energy < .7
    assert bool(l.h) == h
    with pytest.raises(ValueError):
        l.data(x, 0)


def test_transforms_and_full_rhs():
    w = Waves(Launch(), 48)
    theta = w.x*w.launch.coord.speed
    T, D, DD = w.launch.coord.basis(theta, w.n)
    q, v = np.random.default_rng(854).normal(size=(2, 8, w.n))*1e-7
    np.testing.assert_allclose(w.physical(q), apply(T, q), atol=1e-18)
    np.testing.assert_allclose(w.project(apply(T, q)), q, atol=1e-18)
    np.testing.assert_allclose(w.gradient(q), apply(D, q), atol=1e-16)
    # Compare against the original Packet equations in the physical variables.
    g = w.grid
    inverse = np.linalg.pinv(T)
    g.D, g.D2 = D@inverse, DD@inverse
    force = g.rhs(apply(T, change(q, -1)), apply(T, change(v, -1)))
    np.testing.assert_allclose(w.rhs((q, v))[1], apply(inverse, change(force)), atol=2e-13)


@pytest.mark.parametrize("sine,damping", [(False, 0), (False, 20), (True, 5)])
def test_live_tip(sine, damping):
    w = Waves(Launch(), 96, damping, sine)
    z = np.stack([w.evolve(sign, probe.FIRST[:121], 4) for sign in (1, -1)])
    check = probe.diagnostics(z)
    assert check['quiet'] and check['resolved']
    assert np.all(z[:, 60:, 1] > 0)
    assert max(abs(z[0, :, 1]-z[1, :, 1])) == pytest.approx(3.1764e-6, rel=1e-4)


def test_strict_consecutive_and_refined():
    a = np.array([[1., -1.]]*9).T
    b = a.copy()
    assert probe.opposite(a, b, .1) == 9
    b[1, 4] = .7
    assert probe.opposite(a, b, .1) == 4
    assert probe.opposite(a, b, 1.) == 0


def test_registered_windows():
    r = read("results")
    for key in ("full", "half", "off", "viscosity", "galerkin"):
        assert all(x["quiet"] and x["resolved"] for x in r[key]["first_checks"])
        assert r[key]["first"]["detected"] == (key != "off")
    assert r["off"]["first"]["peak"] < 1e-12
    assert 3.5 < r["ratio"] < 4.5
    assert r["full"]["first"]["peak"] == pytest.approx(3.1764e-6, rel=1e-4)
    assert not any(x["resolved"] for x in r["full"]["all_checks"])
    assert "return" not in r["full"]
    for key in ("viscosity", "galerkin"):
        assert all(x["resolved"] for x in r[key]["all_checks"])
        for part in ("first", "return"):
            window = r[key][part]
            assert window["detected"] and max(window["displacement_run"], window["rate_run"]) < 5
    assert r["method_change"][0] < 2e-10


def test_static_estimate_and_failed_circle_prediction():
    rim = read("rim")
    for r in rim:
        assert abs(r["neighbor"]["period"]-r["target"]) < 1e-12
        j = r["lapse"]*r["delta"]*r["I"]/(2*K*r["W_E"]*r["omega"]*.001)
        assert j == pytest.approx(r["action_over_b3"])
    assert 30 < rim[3]["action_over_b3"]/rim[1]["action_over_b3"] < 32
    spaces = [read("exchange_"+name) for name in ("70", "80")]
    for s in spaces:
        assert len(s["rows"]) == 8 and all(x["passed"] for x in s["rows"])
    for sign in (1, -1):
        peaks = np.array([[x["peak_circle"] for x in s["rows"]
                           if x["size"] == .001 and x["sign"] == sign] for s in spaces])
        assert peaks[1, 1]-peaks[0, 1] > 5*max(abs(peaks[:, 1]-peaks[:, 0]))


def test_exchange_pair_is_time_reversed_and_comparison_replays():
    from experiments.incoming_neck.compare import compare
    from experiments.incoming_neck.launch import space
    from geometrodynamics.waves.vortex_packet import Packet, Modes

    p, _ = space()
    model, modes = Packet(p, 48), Modes(p, 56)
    q, v = model.launch(modes, .001*p['b']**3, 0, 1)
    a, b = model.launch(modes, .001*p['b']**3, 0, -1)
    np.testing.assert_allclose(a, q, atol=1e-14)
    np.testing.assert_allclose(b, -v, atol=1e-14)
    result = compare([read('exchange_70'), read('exchange_80')], read('rim'))
    assert result == read('compare')
    assert all(x['even_twice'] > 0 and x['even_mean'] > 0 for x in result['exploratory'])


def test_proper_time_and_static_shape_controls():
    from experiments.closure_ledger.second_flux_probe import allowed

    clock = read("clock")
    assert clock["runs"] == [0, 0]
    for row in clock["grids"]:
        assert row["peak"] == pytest.approx(3.17648e-6, rel=1e-5)
    scan = read("shapes")
    rows = scan["rows"]
    assert len(rows) == 90
    assert {(x["k"], x["m"], x["mirror"]) for x in rows} == {
        (k, m, parity) for k in range(9) for m in range(5) for parity in (-1, 1)}
    assert set(scan['ways']) == {'first', 'second'}
    for way in scan['ways']:
        roots = []
        for x in rows:
            args = x["k"], x["m"], x["mirror"]
            assert x["allowed"] == [allowed(*args, turn) for turn in (False, True)]
            assert x[way]["unmatched"] == 0
            if x[way]["grow"]:
                assert not any(x["allowed"])
                roots.extend([(*args, *root) for root in x[way]["grow"]])
        assert len(roots) == 1 and roots[0][:4] == (1, 0, 1, 1)
        assert complex(*roots[0][-2:]) == pytest.approx(.115802, abs=1e-6)
