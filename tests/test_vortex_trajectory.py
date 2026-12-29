"""Exercise the interval formulae against the original real-space equations."""
import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.vortex_launch import certificate as launch
from experiments.vortex_trajectory import propose as model


def test_constraints_and_accelerations(tmp_path):
    if not shutil.which("g++"):
        pytest.skip("C++20 required")
    # Make a deliberately off-shell trajectory. A test only on solutions
    # with nearly vanishing defects can miss a sign or a normalization.
    source = tmp_path/"check.cpp"
    source.write_text(r"""
#include "check.hpp"
int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto& rows,auto&,auto&,const Chart& map,int n,int){
        Table tab(n);
        Schedule t(16);
        for(int phase:{0,1}) {
            Proposal p;
            p.outer(pi/(2*map.x.back()));
            for(int i:{1,57,189,339,507}) {
                Background b(map,rows[phase],i,n,0);
                Space x(tab,i,pi/(2*map.x.back()),0);
                Point v=Slice(x,p).at(t.row[8]);
                auto [H,M]=Check{}.start(b,p,x,v,phase);
                cout<<H.r.mid()<<" "<<M.r.mid();
                for(auto z:b.residual(v)) cout<<" "<<z.r.mid();
                cout<<"\n";
            }
        }
    });
}
""")
    binary = tmp_path/"check"
    subprocess.run(["g++", "-std=c++20", "-O2", "-ffp-contract=off",
                    "-I", str(model.HERE), str(source), "-o", str(binary)], check=True)
    data = model.DATA
    encoded = "".join(launch.encode(data, p) for p in range(2))
    coeff = np.zeros((8, 168, 105))
    coeff[:, :3, :3] = np.random.default_rng(731).normal(0, 1.e-4, (8, 3, 3))
    coeff[0, 0] += (coeff[1]-coeff[0]).sum(axis=0)
    psi = np.zeros(168)
    psi[:2] = 2.e-5
    encoded += 2*("168 105 -.0061\n"+" ".join(
        map(str, np.r_[psi, -psi, coeff.ravel()].tolist()))+"\n")
    out = subprocess.check_output([binary, "512", "16"], text=True, input=encoded)
    actual = np.loadtxt(out.splitlines()[2:]).reshape(2, 5, 10)

    p = model.space()
    coord = model.Coordinate(p)
    grid, basis = model.Samples.monitor(SimpleNamespace(n=128, p=p, coord=coord))
    y, v, acc = [np.einsum("ijk,ik->ij", basis[:, :, :3], coeff[:, :3]@a)
                 for a in (np.r_[1, 0, -1, np.zeros(102)], np.eye(105)[1]*4,
                           np.eye(105)[2]*64)]
    rhs = model.change(grid.rhs(model.change(y, -1), model.change(v, -1)))-acc
    rhs[4:6] *= grid.W
    for phase in range(2):
        row = data["launches"][phase]
        series = np.zeros((8, 241))
        for i, vals in enumerate(row["slow"]+row["packet"]):
            series[i, (2 if i == 0 else int(i in (3, 4)))::2] = vals
        series[0, 0] = series[1].sum()-series[0].sum()
        f = series@np.cos(np.outer(np.arange(241)*np.pi/(2*p["end"]), grid.ell))
        pos = np.zeros_like(f)
        P = basis[2, :, :2]@psi[:2]
        pos[:3] = P
        vel = -.0061*f
        vel[:3] += .0061*P
        pos[6:] = (1-phase)*f[6:]
        vel[6:] = phase*f[6:]*np.exp(np.array([[-4], [2]])*P)
        H, M = grid.rhs(pos, vel, True)
        expected = np.vstack([H, M, rhs]).T[[0, 28, 94, 169, 253]]
        np.testing.assert_allclose(actual[phase], expected, atol=1.e-9, rtol=1.e-8)


def test_archived_coverage_and_signs():
    import json

    results = json.loads((model.HERE/"bounds.json").read_text())
    runs = {(r["mesh"], r["window"], r["phase"]): r for r in results}
    assert len(runs) == len(results) == 8
    for phase in (0, 1):
        for mesh, window in ((1024, 80), (1024, 160), (1536, 120), (1536, 240)):
            r = runs[mesh, window, phase]
            points = {b["time"]: b for b in r["bounds"]}
            assert points[.25]["axis_rate_lower"] > 0
            assert max(r["constraint"]) < 1.5e-9
            assert 0 < max(r["residual"]) < 1.5e-8
            if (mesh, window) == (1024, 80):
                assert .48 < r["through"] < .5 and "stop" in r and .5 not in points
                continue
            assert r["through"] == .5 and "stop" not in r
            assert points[.375]["axis_log_gain_lower"] > 0
            assert points[.5]["axis_rate_lower"] < 0
            if window == 240:
                assert points[.3125]["axis_rate_lower"] > .00068
                assert points[.4375]["axis_log_gain_lower"] > 6.6e-5
                assert points[.5]["affine_error"] < .00288


def test_incomplete_output_is_rejected():
    from experiments.vortex_trajectory.certificate import parse

    output = ("0 "*17+"\n")*2+"window 160\n0 start "+"1 "*28+"\n"
    with pytest.raises(ValueError, match="invalid propagation"):
        parse(output+"0 2 .5 0 0 0 "+"0 "*15+"\n", 1024, 160)
    with pytest.raises(ValueError, match="unexpected failure"):
        parse(output+"0 stop 1 launch caps\n", 1024, 160)


def test_interpolation_margins():
    # Independent arithmetic check of all three contour tails and the
    # oversampling needed to apply the linear interpolation inequality.
    from decimal import Decimal as D

    for bound, width, degree, gaps, epsilon in (
        ("1e28", D(".89")/32, 3840, 7168, "1e-15"),
        ("1e28", D(".296875"), 360, 512, "1e-15"),
        ("1e10", D(".89")/32, 2200, 7168, "1e-14"),
    ):
        ratio = (-width).exp()
        assert 2*D(bound)*ratio**(degree+1)/(1-ratio) < D(epsilon)
        assert (D("3.142")*degree/gaps)**2 < 8
