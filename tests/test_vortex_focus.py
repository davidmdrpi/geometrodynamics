"""Local solver checks, independently scored archived crossings and failure injection."""

from copy import deepcopy
import json

import numpy as np
import pytest

from experiments.closure_ledger import vortex_focus_probe as probe
from geometrodynamics.bulk.neck_focus import (Patch, edge_derivatives, inward_margin,
                                               reduced_crossings, stencil)

DATA = probe.ROOT/"runs/20261226_vortex_focus_probe"


@pytest.mark.parametrize("degree", [0, 2, 4, 6, 8, 10])
def test_even_stencil_at_axis_and_interleaved_nodes(degree):
    n = 32
    x = (np.arange(n)+.5)/n
    I, dx, dxx = stencil(n, 0.)
    tx, txx = edge_derivatives(n)
    for nodes, first, second in ((x, dx, dxx), (x+.5/n, tx, txx)):
        poly = np.polynomial.Polynomial.basis(degree)
        for k, d in enumerate((first, second), 1):
            np.testing.assert_allclose(n**k*(d@poly(nodes))[:-5],
                                       poly.deriv(k)(nodes[:-5]), atol=2e-9)
    np.testing.assert_allclose((I@x**degree)[:-5], x[:-5]**degree, atol=1e-13)
    for shift in (-.5, -.25, .25, .5):
        J = stencil(n, shift)[0]
        np.testing.assert_allclose((J@x**degree)[:-5], (x+shift/n)[:-5]**degree, atol=1e-12)


def test_static_patch_and_remesh():
    p, _ = probe.opening.setup()
    m = Patch(p, .0005, .04)
    y = np.zeros((8, m.n))
    (q, v), (dt, tau) = m.step(y, y, .001)
    assert dt > 0 and tau == pytest.approx(dt*p["lapse"])
    assert np.max(abs(q))+np.max(abs(v)) == 0.
    child = Patch(p, .00025, .04, 1)
    x = np.broadcast_to(m.ell**2, y.shape)
    np.testing.assert_allclose(m.refine(x, y)[0][0], child.ell**2, atol=1e-14)
    tiny = Patch(p, .0005/2**24, .04, 24)
    np.testing.assert_allclose(tiny.W, tiny.ell, rtol=1e-8)
    assert np.max(tiny.errors(y, y)) == 0


def test_magnetic_limit_matches_exact_reflection():
    # With zero electric data, u'^2 + X exp(4u)/4 is conserved.
    ref = dict(radius=1., a=-.38, E=0., Eprime=0., magnetic=.01)
    result = reduced_crossings(ref, [1e-7], np.sqrt(2))
    exit_point = result["crossings"][0]
    bound = 1-.38-np.sqrt(.38**2+.01/4)
    assert inward_margin(ref, np.sqrt(2)) == pytest.approx(bound)
    assert exit_point["ratio"] == pytest.approx(bound, rel=1e-8)
    assert exit_point["a"] == pytest.approx((.62-bound)/bound, rel=1e-8)


@pytest.fixture(scope="module")
def archive():
    return json.loads((DATA/"probe.json").read_text())


def test_data_cover_all_checkpoints(archive):
    assert len(archive["runs"]) == 12
    for row in archive["runs"]:
        x = np.loadtxt(DATA/row["file"], delimiter=",", skiprows=1)
        assert np.isfinite(x).all()
        assert np.all(np.diff(x[:, 0]) > 0) and np.all(np.diff(x[:, 3]) < 0)
        assert np.all(x[:, 4] < 0)
        # Elapsed coordinate time eventually rounds flat. Check interval clocks directly.
        for e in row["events"]:
            np.testing.assert_allclose(x[e["index"], 3:3+len(probe.FIELDS)],
                                       [e[k] for k in probe.FIELDS], rtol=1e-10)
            assert e["interval"] > 0
        assert inward_margin(row["events"][6], np.sqrt(2)) > .22


def group(archive, score):
    base = 96 if score["phase"] == 0 else 128
    return [r for r in archive["runs"] if r["n"] in (base, base-16)
            and r["variant"].endswith("_extra") == score["extra"]]


def test_archived_verdict_and_recomputed_prediction(archive):
    for score in archive["checks"]:
        rows = group(archive, score)
        assert probe.judge(rows) == score
        assert score["through_one"] and score["through_quarter"]
        assert 2.**-19 in score["verified"]
        assert all(a["passed"] for a in score["scores"])
        for row in rows:
            points = row["events"]
            reduced = reduced_crossings(points[6], [e["radius"] for e in points[7:]], np.sqrt(2))
            assert reduced["reversal"] == pytest.approx(row["reduced"]["reversal"], rel=1e-7)
            assert reduced["crossings"][14]["ratio"] == pytest.approx(
                row["reduced"]["crossings"][14]["ratio"], rel=1e-7)


@pytest.mark.parametrize("failure", ["clock", "speed", "curvature", "constraint", "axis", "sign"])
def test_stop_at_first_disagreement(archive, failure):
    rows = deepcopy(group(archive, archive["checks"][1]))
    event = rows[-1]["events"][4]
    if failure in ("constraint", "axis"):
        event["maxima"][4 if failure == "constraint" else 9] = 1e-4
    elif failure == "sign":
        event["speed"] *= -1
    else:
        event["interval" if failure == "clock" else failure] *= 1.2
    assert probe.judge(rows)["verified"] == [3., 2., 1., .5]


def test_initial_zoom_disagreement_survives_followup(archive):
    baseline, held, extra = archive["checks"]
    assert baseline["verified"][-1] == 2.**-19
    assert held["verified"] == extra["verified"] == probe.RADII
    assert all(s["magnetic"] is None for s in baseline["scores"])
    assert all(s["magnetic"]["ratio_error"] > .3 for s in held["scores"])


def test_integral_drift_on_final_fine_traces(archive):
    for r in archive["runs"]:
        if (r["n"], r["variant"]) not in [(96, "fine_extra"), (128, "fine")]:
            continue
        x = np.genfromtxt(DATA/r["file"], names=True, delimiter=",")
        x = x[r["events"][6]["index"]:]
        f = (x["rt"]/x["rt"][0])*(x["radius"]/x["radius"][0])**3*np.exp(x["w"]-x["w"][0])
        B = f*(1+x["w_ratio"])
        I = f**2*(x["w_ratio"]**2+x["magnetic"]*(1+x["E"]**2)/4
                  +(x["Eprime"]+x["Pi_prime"])**2/8)
        assert max(abs(B/B[0]-1)) < 2e-7
        assert max(abs(I/I[0]-1)) < 3e-7
        assert min(B-np.sqrt(I)) > .22
