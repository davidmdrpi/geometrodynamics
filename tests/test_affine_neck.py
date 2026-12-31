"""Independent optical solutions, live evolution, and failure paths."""
import json

import numpy as np
import pytest

from experiments.affine_neck import probe, rays, scan
from geometrodynamics.bulk.null_beam import affine, propagate


def test_affine_clock_uses_square_of_lapse_and_local_normalization():
    t = np.linspace(0., 1., 81)
    s = affine(t, 2+t, .5, .1)
    assert s == pytest.approx(((2+t)**3-2.5**3)/(.75), abs=1e-10)


def test_a_polar_zero_is_not_a_caustic_of_every_beam():
    s = np.linspace(-1., 1., 401)
    r, w = np.ones_like(s), np.sin(s)
    out = propagate(s, s*0, s*0+1, r, w)
    assert out["caustic"] is None and out["section"]["log_area"] == 0.
    assert out["bulk"]["log_area"] == pytest.approx(np.log(np.cos(1.)), abs=1e-9)
    assert out["bulk"]["expansion"] == pytest.approx(-np.tan(1.), abs=1e-9)
    assert out["orbit_error"] < 1e-9
    assert rays.from_lengths(s, r, w) == pytest.approx([1., np.cos(1.)], abs=1e-7)


def test_exact_area_and_shear_in_a_trace_free_tidal_field():
    s = np.linspace(-.7, .7, 601)
    a = .2
    omega = np.sqrt(3*a)
    r = np.cosh(s*np.sqrt(a))
    w = np.sin(s*omega)/omega
    out = propagate(s, a+s*0, s*0, r, w)
    assert out["bulk"]["ricci"] == pytest.approx(0., abs=1e-10)
    assert out["bulk"]["shear"] > 0 and out["bulk"]["expansion"] < 0
    assert out["section"]["expansion"] > 0 and out["section"]["shear"] == 0
    assert out["bulk"]["residual"] < 1e-8
    assert np.exp(out["bulk"]["log_area"]) == pytest.approx(np.cosh(np.sqrt(a))**3*np.cos(omega))


def test_true_caustic_stops_scoring():
    s = np.linspace(-.6, .6, 101)
    out = propagate(s, s*0, 4+s*0, 1+s*0, np.sin(2*s)/2)
    assert out["caustic"] == pytest.approx(np.pi/4-.5)
    assert "bulk" not in out
    with pytest.raises(ValueError):
        propagate(s/2, s*0, s*0, 1+s*0, s)


def test_resolve_between_samples_and_count_multiple_crossings():
    u = np.arange(0., .901, .01)
    result = scan.peak(u, .000004-(u-.405)**2)
    assert result["when"] == pytest.approx(.405)
    assert result["duration"] == pytest.approx(.004)
    assert scan.peak(u, np.sin(10*np.pi*u))["duration"] == pytest.approx(.4)
    with pytest.raises(ValueError):
        scan.peak(u[:50], u[:50])


def test_live_pulse_and_ray(tmp_path):
    # Lower resolution smoke test, never a scoring grid.
    row = scan.simulate(tmp_path, 175, 1, 160, 2)
    actual = rays.beam(tmp_path, 160, 1, 0.)
    assert row["peak"] == pytest.approx(.01613, abs=.002)
    assert actual["axis_C"] == pytest.approx(actual["centre_C"], abs=.0001)
    assert actual["section"]["log_area"] == pytest.approx(.33283, abs=.0005)
    assert actual["bulk"]["log_area"] == pytest.approx(-1.01349, abs=.002)


def test_rescore_and_independent_lengths():
    archive = probe.read()
    result = probe.judge(archive)
    assert result == json.loads((probe.HERE/"scores.json").read_text())
    assert [result[f"P{i}"] for i in range(1, 6)] == [True, True, True, False, True]
    assert [a["minus_larger"] for a in result["ordering"]] == [False, True]*3
    assert len(archive["dense"]) == 6
    for x, dense in zip(archive["beams"][:6], archive["dense"], strict=True):
        assert (x["shift"], x["sign"]) == (dense["shift"], dense["sign"])
        for section in probe.SCREENS:
            assert abs(x[section]["log_area"]-dense[section]["log_area"]) < 4e-7
    for x in archive["beams"]+archive["dense"]:
        np.testing.assert_allclose(x["history"][-1][1:3], x["length_check"], atol=1.4e-5, rtol=0.)


@pytest.mark.parametrize("what", ["missing", "duplicate", "short", "nonfinite"])
def test_invalid_records(what):
    data = probe.read()
    if what == "missing":
        data["pulses"].pop()
    if what == "duplicate":
        data["beams"].append(data["beams"][1])
    if what == "short":
        data["beams"][0]["history"].pop()
    if what == "nonfinite":
        data["pulses"][0]["peak"] = np.nan
    with pytest.raises(ValueError):
        probe.judge(data)


@pytest.mark.parametrize("key,value", [("orbit_error", .001), ("minimum", -.1),
                                       ("caustic", .2), ("centre_C", 1.), ("u", .1)])
def test_optical_error_does_not_erase_late_check(key, value):
    data = probe.read()
    data["beams"][0][key] = value
    score = probe.judge(data)
    assert score["P2"] is None and score["P5"] is True


def test_time_windows_have_separate_gates():
    data = probe.read()
    pulse = next(x for x in data["pulses"] if x["X"] == 175)
    pulse["all_errors"][0] = .01
    assert probe.judge(data)["P5"] is None and probe.judge(data)["P1"] is True
    pulse["errors"][0] = .01
    assert probe.judge(data)["P1"] is None


def test_unresolved_shear_threshold_is_unscored():
    data = probe.read()
    for x in data["beams"]:
        if x["sign"] == 1 and not x["shift"]:
            m = x["bulk"]
            new = -.05*m["expansion"]+1e-10
            m["dilution"] += m["shear"]-new
            m["shear"] = new
    score = probe.judge(data)
    assert score["P3"] is None and score["P2"] is True


def test_quiet_space_and_shear_budget():
    data = probe.read()
    baseline = data["quiet"]
    plus, minus = [next(x for x in data["beams"] if x["n"] == 512 and
                        x["sign"] == j and x["shift"] == 0.) for j in (1, -1)]
    assert baseline["section"]["log_area"] > plus["section"]["log_area"] > 0
    assert baseline["bulk"]["log_area"] < plus["bulk"]["log_area"] < 0
    a, b = plus["bulk"], minus["bulk"]
    assert (a["shear"]-b["shear"])/(b["expansion"]-a["expansion"]) == pytest.approx(.7965, abs=.0001)
