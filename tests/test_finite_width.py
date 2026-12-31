"""Independent port, dispersion, work, launch and contrast checks."""
import numpy as np
import pytest

from experiments.finite_width import experiment as ex, maxwell as mw, score


def test_mass_and_weak_energy():
    x, m, k = mw.mesh(5)
    assert m.sum() == pytest.approx(.6)
    assert np.max(abs(k@np.ones_like(x))) < 1e-10
    assert (x@k@x) == pytest.approx(.6, abs=1e-11)
    assert np.all(m > 0) and np.all(np.diff(x) > 0)
    p = mw.Pulse(8, .4, .6)
    drive = p.incoming(np.arange(501)/1000, 6.)
    assert p.load*np.sum(drive**2)/1000 == pytest.approx(1.)
    assert not drive[400:].any()


def test_free_and_short_time():
    assert ex.free()["T"] == pytest.approx(1, abs=1e-6)
    x, m, k = grid = mw.mesh(10)
    r, = mw.solve(grid, np.zeros((501, 2, len(x))), [mw.Pulse(0)], 1., 2)
    assert r["E"] > .99999 and r["R"] < 1e-6 and r["T"] < 1e-6
    assert r["W"] == 0


def test_uniform_barrier_against_frequency_domain():
    # Exact harmonic transfer between two unit-impedance lines. Padding
    # separates the finite observation time from periodic wrap-around.
    grid = mw.mesh(16)
    dt = .00025
    n = 2**18
    pulse = mw.Pulse(1)
    w = np.fft.fftfreq(n, dt)*2*np.pi
    k = np.sqrt(w**2-100+0j)
    factor = np.zeros_like(k)
    good = w != 0
    factor[good] = 1/(np.cos(.6*k[good])+1j*(w[good]**2+k[good]**2)
                      *np.sin(.6*k[good])/(2*w[good]*k[good]))
    signal = pulse.incoming(dt*np.arange(1601), 10.)
    velocity = np.fft.ifft(factor*np.fft.fft(signal[:, 0]+1j*signal[:, 1], n))
    expected = np.sum(abs(velocity[:4800])**2)*dt+.5*dt*abs(velocity[4800])**2
    z = np.zeros((1201, 2, len(grid[0])))
    z[:, 0] = np.log(np.sqrt(50.))
    row, = mw.solve(grid, z, [pulse], 10., 4)
    assert .1 < expected < .99
    assert row["T"] == pytest.approx(expected, abs=2e-6)
    assert row["W"] == 0 and row["peak"] < 1e-7


@pytest.mark.parametrize("rate", [-.1, .1])
def test_work_changes_sign(rate):
    grid = mw.mesh(8)
    z = np.zeros((301, 2, len(grid[0])))
    z[:, 0] = 1+rate*np.arange(len(z))[:, None]/1000
    z[:, 1] = rate
    row, = mw.solve(grid, z, [mw.Pulse(1, .2)], 5., 2)
    assert row["W"]*rate > 1e-6 and row["peak"] < 1e-7
    assert score.valid_wave(row)
    assert not score.valid_wave(dict(row, W=0.))
    assert not score.valid_wave(dict(row, peak=5e-5))
    assert not score.valid_wave(dict(row, S=2.))


def test_phase_and_energy_thresholds():
    def row(t, s=.5, peak=1e-9):
        return dict(T=t, S=s, peak=peak)
    base = [row(.5), row(.5)]
    low = [row(.499, .499)]*2
    high = [row(.503)]*2
    a = score.contrast(base, low, high)
    assert a["small"] and a["resolved"] and a["extra_larger"]
    assert not score.contrast(base, [row(.499, .501)]*2, high)["resolved"]
    assert not score.contrast(base, [row(.499, .499, .0003)]*2, high)["resolved"]
    assert score.contrast(base, low, low)["extra_larger"] is None
    assert score.contrast(base, [row(.49)]*2, high)["small"] is None
    assert not score.contrast(base, [row(.48)]*2, high)["small"]


def test_sign_pair_and_launch_controls():
    a = ex.prepare(100)
    assert ex.equal_stress(ex.Capture(a, 48, damping=20))
    meta = dict(X=100, sign=1, matched=True, reserve=a.min_fraction, flux=abs(a.residual),
                energy=a.energy, errors=[0., 0., 0.])
    assert score.valid_launch("plus", meta)
    assert not score.valid_launch("minus", meta)
    assert not score.valid_launch("raised", meta)
    assert not score.valid_launch("plus", dict(meta, errors=[0., 1e-6, 0.]))

def archived():
    import json
    from pathlib import Path

    root = Path(ex.__file__).parent
    return {k: json.loads((root/f"{k}.json").read_text()) for k in ex.CASES}


def test_archive_and_budget_vetoes():
    data = archived()
    out = score.summarize(data)
    assert all(all(b) for b in out["gates"].values())
    a = data["minus"]["fine"]["waves"][2]
    a["peak"] = 5e-5
    bad = score.summarize(data)
    assert not bad["gates"]["minus"][2]
    assert bad["comparisons"][2] is None and bad["P3"] is None
    data["plus"]["log_difference"] = .001
    with pytest.raises(ValueError):
        score.summarize(data)


def test_refinement_veto_and_ordering():
    data = archived()
    r = data["raised"]["coarse"]["waves"][2]
    r["T"] += .0003
    r["R"] -= .0003
    r["S"] = r["T"]/(r["T"]+r["R"])
    assert score.valid_wave(r)
    out = score.summarize(data)
    assert out["P3"] is None and out["comparisons"][2]["extra_T"] is None
    assert out["comparisons"][2]["phase_T"] is not None
