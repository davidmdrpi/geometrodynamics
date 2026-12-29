"""Independent quadratic extraction and matched characteristic replay."""
import json
import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.vortex_forcing import certificate as cert

DATA = json.loads((cert.launch.HERE/"data.json").read_text())


@pytest.fixture(scope="module")
def sampler(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++20 required for the interval checker")
    tmp = tmp_path_factory.mktemp("forcing")
    src = tmp/"sample.cpp"
    src.write_text(r"""
#include "quadratic.hpp"
int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto& rows,auto& both,auto&,const Chart& map,int n,int) {
        Chart real(rows[0],map.step*map.cells,n,0);
        // Antisymmetric position copies must not force a reaction.
        Line b(real,109,0);
        for(int k=8;k<M;k++) {
            Vec<C> left{},right{};
            left[k]=1;
            right[k]=-1;
            for(int sign:{1,-1}) {
                auto out=apply_line(b,sign,left,right,true);
                for(int i=0;i<8;i++) require(out[i].size().h<1e-20,"copy feedback");
            }
        }
        for(int p:{0,1}) {
            for(int i:{2,29,100,245}) {
                auto f=coefficients(real,i,rows[p],p,0,I(-.0061));
                for(double t:{0.,.125,.25}) {
                    for(auto a:f.at(t)) cout<<a.r.mid()<<" ";
                    cout<<"\n";
                }
            }
            // With zero error and no higher terms, the degree-two
            // majorant must lie below the full nonlinear bound.
            for(double time:{.001,.125,.25,.5}) {
                Fields tail,base;
                residuals(both[p],State{},time,tail,base);
                Fields q=pure(both[p],time);
                for(int i=0;i<8;i++) require(q[i].l<=tail[i].h,"pure majorant");
            }
            // A one-sided check misses a dropped quadratic monomial.
            // After rescaling, all terms beyond degree two must be tiny.
            auto& b=both[p];
            for(int j=5;j<=12;j++) {
                b.a.f[j]=b.a.f[j]/4096;
                b.a.fx[j]=b.a.fx[j]/4096;
            }
            auto& f=b.slow;
            for(auto* x:{&f.j1,&f.jx,&f.e1,&f.m1}) *x=*x/4096;
            for(double time:{.125,.25,.5}) {
                Fields tail,base;
                residuals(b,State{},time,tail,base);
                Fields q=pure(b,time);
                for(int i=0;i<8;i++)
                    require(q[i].l<=tail[i].h && tail[i].h<=1.00005*q[i].l+1e-30,
                            "quadratic limit");
            }
        }
    });
}
""")
    subprocess.run(["g++", "-std=c++20", "-O2", "-ffp-contract=off",
                    "-I", str(cert.HERE), str(src), "-o", str(tmp/"sample")], check=True)
    encoded = "".join(cert.launch.encode(DATA, p) for p in (0, 1))
    out = subprocess.check_output([tmp/"sample", "256", "20"], text=True, input=encoded)
    return np.loadtxt(out.splitlines()[2:]).reshape(2, 4, 3, 8)


@pytest.mark.parametrize("phase", (0, 1))
def test_quadratic_against_original_equations(sampler, phase):
    from experiments.vortex_background.reference import space
    from geometrodynamics.waves.vortex_energy import Coordinate, Samples, change

    p = space()
    grid, _ = Samples.monitor(SimpleNamespace(n=128, p=p, coord=Coordinate(p)))
    grid.background_acc = None
    fields = DATA["launches"][phase]
    coeff = np.zeros((8, 241))
    for i, row in enumerate(fields["slow"]+fields["packet"]):
        coeff[i, (2 if i == 0 else int(i in (3, 4)))::2] = row
    coeff[0, 0] = coeff[1].sum()-coeff[0].sum()
    ref = coeff@np.cos(np.outer(np.arange(241)*np.pi/(2*p["end"]), grid.ell))
    ref[:6] *= -.0061
    v = ref.copy()
    v[6:] *= phase
    for j, t in enumerate((0., .125, .25)):
        y = t*ref
        if not phase:
            y[6:] = ref[6:]
        # Project the full original RHS onto degree two via roots
        # of unity. Linear terms, including all changes of variables
        # in the weighted null pairs, have zero projection.
        z = np.exp(2j*np.pi*np.arange(12)/12)
        q = np.mean([change(grid.rhs(a*y, a*v))/(a*a) for a in z], axis=0)
        q[4:6] *= grid.W
        np.testing.assert_allclose(sampler[phase, :, j], q[:, [2, 29, 100, 245]].T,
                                   rtol=2.e-6, atol=3.e-12)


def test_both_arms_replay(tmp_path):
    if not shutil.which("g++"):
        pytest.skip("C++20 required for the interval checker")
    start = cert.launch.build(tmp_path)
    for phase in range(2):
        cert.signed.strip.initial(start, DATA, phase)
    binary = cert.signed.build(tmp_path, cert.HERE)
    row = cert.verify(binary, DATA, *cert.MESHES[0])
    assert row == json.loads((cert.HERE/"bounds.json").read_text())[0]


def test_comparisons():
    rows = json.loads((cert.HERE/"bounds.json").read_text())
    for row, mesh in zip(rows, cert.MESHES, strict=True):
        assert (row["mesh"], row["window"]) == mesh
        assert row["radius"] == cert.signed.WIDTH
        if mesh == (256, 20):
            continue
        for phase in range(2):
            resolved, uniform = row["runs"][phase::2]
            assert resolved["phase"] == uniform["phase"] == phase
            assert resolved["forcing"] == "resolved" and uniform["forcing"] == "uniform"
            assert uniform["through"] < resolved["through"] < .5
            x, y = ({z["time"]: z for z in run["bounds"]} for run in (resolved, uniform))
            assert x[.25]["linear_r"] == y[.25]["linear_r"]
            assert x[.25]["nonlinear_r"] < y[.25]["nonlinear_r"]
            assert x[1/16]["axis_rate_lower"] > .000219
            assert x[1/15]["axis_rate_lower"] > .000014
            assert x[9/32]["explicit_q"][2] < .084
            if mesh in cert.signed.MESHES:
                assert resolved["through"] < 5/16
                if phase == 1:
                    ratio = x[.25]["nonlinear_r"]/y[.25]["nonlinear_r"]
                    assert .49 < ratio < .53
            else:
                assert x[.3]["explicit_q"][2] < .073


def test_linear_diagnostic():
    rows = json.loads((cert.HERE/"budget.json").read_text())["linear_only"]
    for phase in (0, 1):
        a, b = (r for r in rows if r["phase"] == phase and r["time"] == .25)
        assert (a["input"], b["input"]) == ("launch", "residual")
        assert a["log_radius"] > 4500*b["log_radius"] > 0
