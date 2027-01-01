"""Compare the receiver equations with the whole-space solver and try each decision."""
from fractions import Fraction as Q
import json

import numpy as np
import pytest

from experiments.vortex_visibility import run
from geometrodynamics.bulk import vortex_visibility as bounds
from geometrodynamics.bulk.vortex_receiver import Packet, Receiver


@pytest.fixture(scope="module")
def pair():
    p, _ = run.focus.opening.setup()
    return Packet(p, 80), Receiver(p, 240, .48)


def smooth(parent, seed, size):
    """Random fields with the parity of each variable at the axis and at the equator."""
    rng = np.random.default_rng(seed)
    u = np.cos(np.linspace(0, np.pi, 4*parent.n))
    b, end = parent.p["b"], parent.p["end"]
    ell = b*np.sinh(np.arcsinh(end/b)*np.sqrt((1+u)/2))
    cheb = np.polynomial.chebyshev.chebvander(u, parent.n)
    out = []
    for odd in Packet.odd:
        k = np.pi*(np.arange(3)+odd/2)/end
        shape = np.cos(np.outer(ell, k))@rng.normal(size=3)*size
        out.append(np.linalg.lstsq(cheb@parent.rows[int(odd)][-1], shape, rcond=None)[0])
    return np.array(out)


def test_receiver_accelerations_match_the_whole_space_solver(pair):
    parent, m = pair
    y, v = smooth(parent, 3, .04), smooth(parent, 4, .3)
    z = m.transfer(parent, dict(y=y, v=v))
    expected = m.transfer(parent, dict(y=y, v=parent.rhs(y, v)))[1]
    actual = m.rhs(0., z)
    np.testing.assert_array_equal(actual[0], m.f*z[1])
    for i in range(8):
        scale = abs(expected[i, :200]).max()
        np.testing.assert_allclose(actual[1, i, :200], (m.f*expected[i])[:200], atol=3e-3*scale)


def test_constraints_on_a_bent_slice(pair):
    """Sample one space-time function on flat and bent slices through the same events."""
    _, m = pair
    eta, keep = .09, slice(0, 200)
    d, speed, slope = m.ell-m.p["end"], m.bg["N"], m.bg["dN"]
    odd = np.array(Packet.odd)[:, None]
    f = np.where(odd, d, 1+d*d)
    df, ddf = np.where(odd, 1., 2*d)*speed, np.where(odd, 0., 2.)*speed**2
    ddf = ddf+np.where(odd, 1., 2*d)*speed*slope
    t = eta*m.f
    z = np.array([f*t*t, 2*f*t])
    dx, dxx = df*t*t, ddf*t*t
    dx[4] += m.ax
    dxx[4] += m.axx
    # Give the code the acceleration of this function instead of the field equation.
    exact = m.constraints(*z, dx, dxx, 2*df*t)
    sources = m.sources
    m.sources = lambda y, v, gx: 2*f-dxx
    try:
        bent = m.rhs(eta, z, True)
    finally:
        m.sources = sources
    np.testing.assert_allclose(bent[:, keep], exact[:, keep], atol=1e-6)


def test_one_step_has_the_right_taylor_terms(pair):
    parent, m = pair
    z = m.transfer(parent, dict(y=smooth(parent, 5, .01), v=smooth(parent, 6, .1)))
    h = 1e-3
    keep = np.s_[:, :, :150]
    first = m.rhs(0., z)
    probe = 1e-5
    second = (m.rhs(probe, z+probe*first)-m.rhs(-probe, z-probe*first))/(2*probe)
    change = m.advance(0., z, h)-z
    left = change-h*first
    assert abs(left-h*h/2*second)[keep].max() < .05*abs(left)[keep].max()


def test_exact_constants_of_the_belt_and_ray():
    b, d, r = bounds.belt_bounds(), Q("1e-19"), bounds.ray_bounds()
    assert bounds.integral(0, Q(2)) == Q(1, 2) and bounds.integral(2, Q(1)) == 5
    assert b["lifetime"] == Q(".00015")/Q(".96") and b["proper"] == Q(".0000013")/Q("1.2")
    assert b["initial_phi_squared"] > Q(20, 3)
    assert b["weighted_momentum"] == 6*bounds.SN_MAX**2*(1/Q(".46")+1/Q(".46")**2)
    assert b["vortex"] > 12*10**6*bounds.SN_MAX**2*Q(1, 64)*bounds.integral(4, Q(".96"))
    assert r["area_factor"] > Q(3, 16)*Q("1.48")
    assert r["scaled_outgoing"] > Q("1.48")/3-Q("1.05") and r["y"] == Q(9, 4)*d/Q(".00105")


def archived():
    return json.loads((run.HERE/"results.json").read_text())


def test_arrival_clock_and_refined_proper_time():
    for r in archived()["runs"]:
        eta, lapse, proper = np.array([[x[k] for k in ("eta", "lapse", "proper")]
                                       for x in r["rows"]]).T
        # The lapse grows monotonically here, so every interval has simple bounds.
        gain, width = np.diff(proper), np.diff(eta)
        assert np.all(lapse[:-1]*width < gain) and np.all(gain < lapse[1:]*width)


@pytest.mark.parametrize("key, value, message", [
    ("largest_expansion", 1., "failed"), ("distance", 1.7, "failed"),
    ("incoming", [1.]*6, "failed")])
def test_remaining_gates(key, value, message):
    runs = archived()["runs"]
    runs[1][key] = value
    with pytest.raises(ValueError, match=message):
        run.score(runs)


def test_decisions_can_fail(monkeypatch):
    runs = archived()["runs"]
    assert run.score(runs)["early"]
    real = run.emission_range
    for key, value in (("max_curvature", 151.), ("min_speed", -1.)):
        def changed(history, rows):
            return dict(real(history, rows), **{key: value})

        monkeypatch.setattr(run, "emission_range", changed)
        altered = archived()["runs"]
        for r in altered:
            r[key] = value
        result = run.score(altered)
        assert result["area"] and not result["early"]
        monkeypatch.setattr(run, "emission_range", real)


def test_refinement_gate(monkeypatch):
    """Two internally consistent runs must still agree with each other."""
    runs = archived()["runs"]
    first = {r["n"]: r["rows"][0] for r in runs}

    def history(n):
        names = ["t_over_T", "tip_over_b", "dR_dtau", "b4K_tip", "tip_lapse", "theta_eq", "log_sphere"]
        x = first[n]
        table = [(1.8, 11., 5., 80., .08, x["expansion"], np.log(x["sphere"])),
                 (1.9, 12.5, 6., 140., .07, x["expansion"], np.log(x["sphere"]))]
        return np.array(table, dtype=[(k, float) for k in names])

    def update(r, shift=0.):
        h = history(r["n"])
        r["start"] += shift
        for x in r["rows"]:
            x["arrival"] += shift
            x["emission"] += shift/r["period"]
            x.update(run.retarded(h, x["emission"], x["lapse"]))
        r.update(run.emission_range(h, r["rows"]))

    monkeypatch.setattr(run, "emission_history", history)
    real = run.emission_range
    monkeypatch.setattr(run, "emission_range", lambda *a: dict(real(*a), samples=1))
    for r in runs:
        update(r)
    run.score(runs)
    update(runs[0], .003)
    with pytest.raises(ValueError, match="refinement"):
        run.score(runs)


def test_reversal_is_visible_nearby_before_whole_space_stop():
    records = json.loads((run.focus.PARENT/"probe.json").read_text())["runs"]
    for n in (80, 96, 112, 128):
        row = next(r for r in records if r["n"] == n and r["replay"])
        turn = next(e["cross"][0] for e in row["events"] if e["name"] == "turn")
        trace = run.emission_history(n)
        # Exclude the last row, which triggered the accuracy stop.
        end = trace["t_over_T"][-2]
        distance = (end-turn)*19.996775176
        assert .285 < distance/1.748465966 < .286
        assert run.retarded(trace, end-.2/19.996775176, 1.)["speed"] < 0
        assert run.retarded(trace, end-1./19.996775176, 1.)["speed"] > 0
