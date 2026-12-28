"""Strip certification and a separate check against the perturbation equations."""
import json
import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.vortex_strip import certificate as cert

DATA = json.loads((cert.local.launch.HERE/"data.json").read_text())
ARCHIVE = json.loads((cert.HERE/"bounds.json").read_text())


@pytest.fixture(scope="module")
def binaries(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++20 required for the interval proof")
    tmp = tmp_path_factory.mktemp("strip")
    return cert.local.launch.build(tmp), cert.build(tmp)


@pytest.mark.parametrize("phase", (0, 1))
def test_transport(binaries, phase):
    start, binary = binaries
    cert.initial(start, DATA, phase)
    for width in (16, 24):
        row = cert.verify(binary, DATA, phase, width)
        assert row == ARCHIVE[2*phase+int(width == 24)]
        for run in row["runs"]:
            count = cert.MODES.index(run["method"])+1
            assert run["passed"] == list(cert.CHECKS[:count])
            assert run["last_slab_end"] < .25
            if count == 3:
                early, mid, last = run["bounds"]
                assert early["axis_rate_lower"] > .0002
                assert mid["explicit_q"][2] < .00021
                assert last["explicit_q"][2] < (.029 if width == 16 else .012)
                assert last["position_tail"] < 2e-9
                assert last["rate_tail"] < 2.2e-7


def test_fail_closed(binaries):
    with pytest.raises(subprocess.CalledProcessError):
        cert.verify(binaries[1], DATA, 0, 0)
    with pytest.raises(ValueError, match="incomplete replay"):
        cert.parse("1 1 1 1\n"+("0 0 0 0 0 0 0 0\n"*3), DATA, 0, 16)


@pytest.mark.parametrize("phase", (0, 1))
def test_first_variation(phase):
    # Apply Packet.rhs in its original variables. The Maxwell and vortex
    # output rates each gain a W, for different reasons.
    from experiments.vortex_background.reference import space
    from geometrodynamics.waves.vortex_energy import Coordinate, Samples, change

    p = space()
    coord = Coordinate(p)
    grid, _ = Samples.monitor(SimpleNamespace(n=192, p=p, coord=coord))
    coeff = np.zeros((8, 241))
    inputs = DATA["launches"][phase]
    for i, row in enumerate(inputs["slow"]+inputs["packet"]):
        coeff[i, (2 if i == 0 else int(i in (3, 4)))::2] = row
    coeff[0, 0] = coeff[1].sum()-coeff[0].sum()
    y = coeff@np.cos(np.outer(np.arange(241)*np.pi/(2*p["end"]), grid.ell))
    eps = 1.e-18
    result = change(grid.rhs(1j*eps*y, np.zeros_like(y, dtype=complex)).imag/eps)
    result[4:6] *= grid.W
    # Remove the packet cross terms bounded separately by the verifier.
    result[6] -= grid.N**2*grid.aH*y[7]/grid.R**6
    result[7] -= grid.N**2*grid.m2*grid.aH*y[6]
    upper = np.array(ARCHIVE[2*phase]["residual"])
    assert np.all(np.max(abs(result), axis=1) < upper+1e-8)
