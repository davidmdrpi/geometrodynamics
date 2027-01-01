"""Exact checks for the round axis corollary. No trajectory fitting."""
import json
from fractions import Fraction as Q

import pytest
import sympy as sp

from experiments.closure_ledger import vortex_continuation_probe as probe
from geometrodynamics.bulk import vortex_tip as tip


def rows():
    path = probe.ROOT/"runs/20261227_vortex_continuation_probe/probe.json"
    return json.loads(path.read_text())["local"]


def test_distinct_limits_from_validated_entry_data():
    limits = [tip.bounds(r["data"], i) for i, r in enumerate(rows())]
    for result, expected in zip(limits, (
            ((".2460414", ".2460420"), (".1693054", ".1693057"),
             (".57882082", ".57882088"), ("1.2538223", "1.2538230")),
            ((".165265", ".167395"), (".221737", ".223157"),
             (".577978", ".578269"), ("1.14709", "1.14954"))), strict=True):
        for k, (lo, hi) in zip(("transverse", "sphere", "curvature", "frequency"),
                               expected, strict=True):
            a, b = result[k]
            assert isinstance(a, Q) and isinstance(b, Q)
            assert Q(lo) < a <= b < Q(hi)
    assert limits[0]["curvature"][0] > limits[1]["curvature"][1]
    assert limits[0]["frequency"][0] > limits[1]["frequency"][1]


def test_planes_and_monotonicity():
    q = sp.Symbol("q")
    p = (1-2*q)/3
    exponents = [q, q, p, p, p]
    direct = 4*(sum((v*(v-1))**2 for v in exponents)
                +sum((v*w)**2 for i, v in enumerate(exponents) for w in exponents[:i]))
    assert sp.expand(direct-tip.coefficient(q)) == 0
    derivative = 16*(5*q-1)*(37*q**2-22*q+4)/27
    assert sp.expand(sp.diff(direct, q)-derivative) == 0
    assert 22**2 < 4*37*4


@pytest.mark.parametrize("x", [Q(0), Q(1, 5), Q(1, 3), Q(1)])
def test_exact_exponential(x):
    lo, hi = tip.power_two(x)
    assert lo**x.denominator <= 2**x.numerator <= hi**x.denominator
    assert hi-lo < Q("1e-10")


def test_bad_entry_rejected():
    data = rows()[0]["data"]
    data["velocities"][2][0] = ".25"
    with pytest.raises(ValueError):
        tip.bounds(data, 0)
