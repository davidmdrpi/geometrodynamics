"""The resolution table in the v1.4.39 notes comes from the saved contraction runs."""

import json

import pytest

from experiments.closure_ledger.vortex_disk_resolution import RUNS, cells


@pytest.mark.parametrize("name", ["fine_extra_96", "fine_128"])
def test_fine_grid_spacing_ratios_and_transverse_expansion(name):
    values = list(cells(name).values())
    assert [round(c) for c, _ in values[:4]] == [52, 18, 3, 1]
    # The estimate needs a contracting transverse scale. It still expands on these slices.
    assert all(rate > 0 for _, rate in values[:4])
    assert values[0][1] == pytest.approx(.39, abs=.005)


@pytest.mark.parametrize("name", ["coarse_extra_80", "coarse_112"])
def test_coarse_grid_spacing_ratios(name):
    counts = [count for count, _ in list(cells(name).values())[:4]]
    assert [round(x) for x in counts[:2]] == [26, 9]
    assert [round(x, 1) for x in counts[2:]] == [1.5, .5]


def test_same_ratio_as_the_characteristic_probe():
    rows = json.loads((RUNS/"20261226_vortex_characteristic_probe/probe.json").read_text())["reconstructions"]
    row = next(r for r in rows if r["n"] == 128 and r["variant"] == "fine")
    count = list(cells("fine_128").values())[21][0]
    assert 1/count == pytest.approx(row["first_cell_over_disk"], rel=1e-9)
