"""Absolute equations, launch controls and late transfer checks."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from experiments.vortex_background import reference
from experiments.vortex_energy import handoff, run
from geometrodynamics.bulk.neck_focus import Patch
from geometrodynamics.bulk.vortex_regularity import profiles
from geometrodynamics.waves.vortex_energy import Galerkin, Samples, apply, change

HERE = Path(reference.__file__).parent


def read(name):
    return json.loads((HERE/name).read_text())


def absolute(ref, x):
    """High precision, physical fields in proper distance. No regularized quotients."""
    om = mp.pi/(2*mp.mpf(ref.end))
    k = [om*j for j in range(241)]
    h = [mp.cos(t*x) for t in k]
    d = [-t*mp.sin(t*x) for t in k]
    dd = [-t*t*b for t, b in zip(k, h)]
    rows = [[mp.mpf(a) for a in row] for row in ref.coeff]
    rows[1][0] = -mp.fsum(rows[1][1:])
    l, w, r, chi, G = [mp.fdot(row, h) for row in rows]
    dl, dw, dr, dc, dg = [mp.fdot(row, d) for row in rows]
    ll, ww, rr, cc, gg = [mp.fdot(row, dd) for row in rows]
    chi += mp.pi/2
    W, R, N = mp.sin(om*x)*mp.exp(w)/om, mp.exp(r), mp.exp(l)
    u = dw+om*mp.cot(om*x)
    du = ww-(om/mp.sin(om*x))**2
    g = G*mp.sin(om*x)
    grad = dg*mp.sin(om*x)+om*G*mp.cos(om*x)
    lap = gg*mp.sin(om*x)+2*om*dg*mp.cos(om*x)-om**2*g
    F = mp.mpf(reference.F)
    B = mp.mpf(reference.FLUX)/(N*R**3)
    H = 4*mp.mpf(reference.Q2)/R**6
    V = reference.LAM+reference.ALPHA*(g*g-reference.VEV2)**2
    force = 4*reference.ALPHA*g*(g*g-reference.VEV2)
    D = u+3*dr
    Wforce = u*D+(V-H)/2+3*B**2/4+(g/W)**2
    Rforce = dr*D+(V+H)/2-B**2/4+(F*mp.sin(chi)**2-2)/R**2
    Sforce = (V-H+B**2/2+F*dc**2-Wforce-3*Rforce+u*u+3*dr**2+grad**2)/2
    acc = [ll+dl**2+Sforce, du+dl*u+Wforce, rr+dl*dr+Rforce,
           cc+dc*(D+dl)-3*mp.sin(2*chi)/(2*R**2), 0,
           (lap+(dl+D)*grad-g/W**2-force)/W, 0, 0]
    C = (-du-u*u-3*rr-6*dr**2-3*u*dr+3/R**2-V
         -(H+B**2+F*(dc**2+3*mp.sin(chi)**2/R**2)+(g/W)**2+grad**2)/2)
    return np.array([float(N*N*a) for a in [*acc, C]])


def test_absolute_residuals():
    ref = reference.Fourier(json.loads((reference.HERE/"data.json").read_text()))
    ell = np.array([.00001, .015, .33, .91, 1.6])
    bg = ref.fields(ell)
    with mp.workdps(55):
        target = np.array([absolute(ref, mp.mpf(x)) for x in ell]).T
    np.testing.assert_allclose(np.vstack([bg["acceleration"], bg["hamiltonian"]]),
                               target, atol=3.e-12, rtol=1.e-6)
    assert abs(target[5]).max() > 1.e-7
    assert abs(target[-1]).max() > 1.e-9


def test_regular_axis_and_magnetic_flux():
    p = reference.space()
    points = np.array([0., 1.e-12, 1.e-7])
    bg = p["fields"](points)
    assert bg["W"][0] == 0 and bg["dW"][0] == 1
    assert bg["g"][0] == 0
    np.testing.assert_allclose(bg["acceleration"][:, 0], bg["acceleration"][:, 1], atol=1.e-12)
    np.testing.assert_allclose(bg["N"]*bg["R"]**3*bg["B"], reference.FLUX)
    y = np.zeros((8, 5))
    x, q, _ = profiles(p, 1.e-8, y, y)
    limit = p["lapse"]*reference.FLUX/(2*p["b"]**3)
    np.testing.assert_allclose(q[4], limit, rtol=1.e-10)
    np.testing.assert_allclose(q[5], p["lapse"]*bg["dg"][0], rtol=1.e-10)


def test_off_equilibrium_evolution():
    p = reference.space()
    a = Galerkin(p, 64, sine=True)
    z = np.zeros((8, a.n))
    np.testing.assert_allclose(a.rhs(z, z), apply(a.project, change(a.grid.background_acc)),
                               rtol=1.e-12, atol=1.e-20)
    patch = Patch(p, .00025, .04)
    zero = np.zeros((8, patch.n))
    bg = p["fields"](patch.ell)
    np.testing.assert_array_equal(patch.rhs(zero, zero), bg["acceleration"])
    C, M = patch.rhs(zero, zero, True)
    np.testing.assert_array_equal(C, bg["hamiltonian"])
    assert not M.any()
    grid, T = Samples.monitor(a)
    zero = apply(T, z)
    assert grid.energy(zero, zero) == pytest.approx(-2*grid.integral@grid.background_C, abs=1.e-22)
    with pytest.raises(ValueError):
        run.initial(a, 0, omit="unknown")
    with pytest.raises(ValueError, match="require the Fourier launch"):
        run.initial(a, 0, modes=object(), omit="momentum")


@pytest.mark.parametrize("n", (96, 128))
def test_grid_balance_on_fourier_background(n):
    from experiments.vortex_launch.replay import projected_initial
    from geometrodynamics.waves.vortex_packet import Packet

    model = Packet(reference.space(), n)
    y, v = projected_initial(model)
    hamiltonian, momentum = model.residual(y, v)
    assert hamiltonian < 1.e-16 and momentum < 1.e-13
    assert abs(model.energy(y, v)) < 1.e-20


def test_momentum_source_identity():
    # At rest the contracted Bianchi identity gives M_t = (P C_0)_x / P.
    from scipy.interpolate import make_interp_spline

    p = reference.space()
    x = np.linspace(.0001, p["end"], 4097)
    f = p["fields"](x)
    N, W, R = f["N"], f["W"], f["R"]
    s, w, r, c, _, g = f["acceleration"][:6]
    u = N*f["dW"]/W
    l = N*f["dR"]/R

    def dx(q):
        return N*make_interp_spline(x, q, k=7)(x, 1)

    D = u+3*l
    C = f["hamiltonian"]
    rate = (-dx(w+3*r)+f["dN"]*(w+3*r)+s*D-u*w-3*l*r
            -N*(f["wound"]*f["dchi"]*c+f["dg"]*W*g))
    inner = slice(10, -10)
    assert np.max(abs(rate[inner])) > 1.e-6
    assert np.max(abs((rate-dx(C)-D*C)[inner])) < 1.e-8


@pytest.mark.parametrize("phase", [0, 1])
def test_matched_spike_controls(phase):
    rows = [r for r in read("controls.json") if r["phase"] == phase]
    old = {r["omit"]: r for r in rows if r["reference"] == "BVP"}
    assert old["momentum"]["peak"][2] > 6.e-6
    assert old["hamiltonian"]["peak"][2] < 1.e-10
    for step in (.012, .006):
        pair = {r["source"]: r for r in rows if r["reference"] == "Fourier" and r["step"] == step}
        assert pair[True]["initial"] == pair[False]["initial"]
        assert pair[False]["peak"][2] > 6.e-6
        assert pair[True]["peak"][2] < pair[False]["peak"][2]/100
        assert run.replay.opening.accurate(pair[True]["peak"])
    fine = [r for r in read("refine.json") if r["phase"] == phase]
    assert {r["n"] for r in fine} == {160, 192}
    assert max(r["peak"][2] for r in fine) < 2.e-11


def test_corrected_transfers_and_enclosures():
    p, _ = run.setup()
    for phase in (0, 1):
        old = handoff.previous(p, phase)
        rows = [r for r in read("handoff.json") if r["phase"] == phase]
        assert {r["cap"] for r in rows} == {.006, .012}
        assert abs(rows[0]["time"]-rows[1]["time"]) < 1.e-9
        for row in rows:
            assert run.replay.opening.accurate(row["maxima"])
            assert row["first_failure"] is None and max(row["patch"][:2]) < 1.e-5
            assert [r["degree"] for r in row["fits"]] == [4, 6]
            for fit in row["fits"]:
                misses = run.replay.misses(old, fit["data"])
                assert misses == pytest.approx(fit["misses"], rel=1.e-6, abs=1.e-18)
                if phase:
                    assert 1.e-5 < misses["Pi_0"] < 1.31e-5
                else:
                    assert not misses
        proofs = [r for r in read("combined.json") if r["phase"] == phase]
        assert {(r["combined"], r["power"]) for r in proofs} == {
            (c, pwr) for c in (True, False) for pwr in (5, 6)}
        for row in proofs:
            assert row["entry"] < 1 and row["bridge"] < 1
            assert row["entry_R_b"][1] < 2.**-19
            if phase:
                assert row["xi"] == 15.234375+row["combined"]/256
        bounds = [r for r in read("bounds.json") if r["phase"] == phase]
        assert max(r["time"] for r in bounds) == 1/32
        assert max(r["total"] for r in bounds) < .0022


def test_replay_first_crossing():
    from experiments.vortex_background.diagnose import inspect

    _, modes = run.setup()
    solver = Galerkin(reference.space(), 128, sine=True)
    restored = inspect(solver, modes, 1, .012)
    solver.grid.background_acc = None
    omitted = inspect(solver, modes, 1, .012)
    assert restored["initial"] == omitted["initial"]
    assert run.replay.opening.accurate(restored["peak"])
    assert omitted["peak"][2] > 1.e-6
    assert restored["peak"][2]*100 < omitted["peak"][2]
