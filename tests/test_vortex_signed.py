"""Independent path sums, physical first variation and continuum checkpoints."""
from fractions import Fraction
from itertools import product
import json
import shutil
import subprocess

import numpy as np
import pytest

from experiments.vortex_signed import certificate as cert

launch = cert.strip.local.launch
DATA = json.loads((launch.HERE/"data.json").read_text())
ARCHIVE = json.loads((cert.HERE/"bounds.json").read_text())


@pytest.fixture(scope="module")
def binaries(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++20 required for characteristic response")
    tmp = tmp_path_factory.mktemp("signed")
    # Test the production recurrence on a constant two-direction stencil.
    # Then evaluate the signed operator at real points without segment padding.
    src = tmp/"sample.cpp"
    src.write_text(r"""
#include "response.hpp"
int main() {
    Transfers tr(12);
    for(auto& row:tr.cell)
        row={{0,0,.75,0},{0,M,.25,0},{M,0,-.25,0},{M,M,.75,0}};
    cout<<setprecision(17);
    for(bool sign:{true,false}) {
        Response r(tr,6,sign);
        for(auto& a:r.K) cout<<a[0][0].h<<" ";
        cout<<"\n";
    }
    I end=read_number();
    int phase;
    cin>>phase;
    array<Coeff,13> rows;
    for(int i=0;i<13;i++) rows[i]=read_series(i==3 || i==8 || i==9,i==1 || i==5);
    Chart map(rows,end,256,0);
    for(int i:{2,29,100,245}) {
        Line line(map,i,0);
        Vec<C> p[2];
        for(auto& a:p) for(auto& v:a) {double x;cin>>x;v=C(x);}
        for(int s=0;s<2;s++) {
            auto out=apply_line(line,1-2*s,p[s],p[1-s]);
            for(auto& v:out) cout<<v.r.mid()<<" ";
            cout<<"\n";
        }
    }
}
""")
    subprocess.run(["g++", "-std=c++20", "-ffp-contract=off", "-O2",
                    "-I", str(cert.HERE), str(src), "-o", str(tmp/"sample")], check=True)
    return tmp/"sample", cert.build(tmp)


def test_signed_paths_and_physical_variation(binaries):
    from types import SimpleNamespace
    from experiments.vortex_background.reference import space
    from geometrodynamics.waves.vortex_energy import Coordinate, Samples, change

    p = space()
    grid, _ = Samples.monitor(SimpleNamespace(n=128, p=p, coord=Coordinate(p)))
    rng = np.random.default_rng(453)
    y, v = rng.normal(size=(2, 8, 256))
    d, dd = rng.normal(size=(2, 8, 256))
    # Arbitrary local spatial jets for the original second-order equations.
    d[1] = d[2]  # same derivative on the sum w+3r
    grid.D, grid.D2 = (np.stack([np.diag(row) for row in a]) for a in (d, dd))
    eps = 1.e-23j
    acc = change(grid.rhs(eps*y, eps*v).imag/eps.imag)
    x, xx = change(d*y), change(dd*y)
    q, t = change(y), change(v)
    u, W, W2 = grid.w, grid.W, grid.wxx
    # Recover e,m,j and j_x from the two regularized positions.
    x[4] = W*(x[4]+2*u*q[4])
    xx[4] = W*(xx[4]+3*u*d[4]*y[4]+2*W2*q[4])
    x[5] = W*(x[5]+u*q[5])
    xx[5] = W*(xx[5]+2*u*d[5]*y[5]+W2*q[5])
    for a in (q, t, acc):
        a[4:6] *= W
    incoming, expected = [], []
    for sign in (1, -1):
        z = t+sign*x
        rhs = acc-xx
        rhs[4] += sign*u*t[4]
        for i in (1, 5):
            z[i] += sign*u*q[i]
            rhs[i] += sign*u*t[i]-(W2-u*u)*q[i]-u*x[i]
        incoming.append(np.vstack((z, np.delete(q, 4, axis=0))))
        expected.append(np.vstack((rhs, np.delete(t-sign*x, 4, axis=0))))
    index = [2, 29, 100, 245]
    values = np.array(incoming).transpose(2, 0, 1)[index]
    buf = launch.encode(DATA, 0)+"\n"+" ".join(map(str, values.ravel().tolist()))
    lines = subprocess.check_output([binaries[0]], text=True, input=buf).splitlines()
    got = np.loadtxt(lines[2:]).reshape(4, 2, 15)
    np.testing.assert_allclose(got, np.array(expected).transpose(2, 0, 1)[index],
                               atol=2e-7, rtol=2e-8)

    for n, upper in enumerate(map(float, lines[0].split())):
        sums = {}
        for path in product((0, 1), repeat=n):
            key = (sum(path), path[-1:] or (0,))
            value = Fraction(1)
            direction = 0
            for turn in path:
                value *= Fraction(3 if turn == direction else turn-direction, 4)
                direction = turn
            sums[key] = sums.get(key, 0)+value
        exact = sum(map(abs, sums.values()))
        assert exact <= upper < exact+1.e-9
    assert upper < .85
    np.testing.assert_allclose(np.fromstring(lines[1], sep=" "), 1, rtol=1.e-8)


def test_small_replay_and_fail_closed(binaries):
    row = cert.verify(binaries[1], DATA, 256, 20)
    assert row == json.loads((cert.HERE/"small.json").read_text())
    for run in row["runs"]:
        assert 0 < run["bounds"][0]["explicit_q"][2] < .001
    with pytest.raises(subprocess.CalledProcessError):
        cert.verify(binaries[1], DATA, 128, 128)
    header = ("0 "*17+"\n")*2
    with pytest.raises(ValueError, match="missing endpoint"):
        cert.parse(header, DATA, 128, 8)
    with pytest.raises(ValueError, match="incomplete characteristic"):
        cert.parse(header+"0 1 2 .1"+" 0"*30, DATA, 128, 8)


def test_registered_targets():
    for row, mesh in zip(ARCHIVE, cert.MESHES, strict=True):
        assert (row["mesh"], row["window"]) == mesh
        assert row["radius"] == cert.WIDTH
        for run in row["runs"]:
            assert run["stop"] == "exponential range"
            if not run["signed"]:
                assert .125 < run["through"] < .25
                continue
            assert .25 < run["through"] < .5
            bounds = run["bounds"]
            assert [b["time"] for b in bounds] == list(map(float, cert.TIMES[:-1]))
            assert bounds[1]["axis_rate_lower"] > .00055
            assert (bounds[2]["axis_rate_lower"] > 0) == (run["phase"] == 0)
            assert bounds[3]["explicit_q"][2] < .000326
            last = bounds[-1]
            assert last["linear_r"]+last["nonlinear_r"] < last["explicit_q"][2] < .0273
            assert last["position_tail"] < 1.3e-9
            assert last["rate_tail"] < 8.2e-8
