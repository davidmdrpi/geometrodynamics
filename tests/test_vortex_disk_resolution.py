"""The resolution table in the v1.4.0 notes comes from the saved contraction runs."""

import json

import pytest

from experiments.closure_ledger.vortex_disk_resolution import RUNS, cells


@pytest.mark.parametrize("name", ["fine_96", "fine_128"])
def test_disk_is_resolved_at_three_radii_and_lost_by_half(name):
    values = list(cells(name).values())
    assert [round(c) for c, _ in values[:4]] == [52, 18, 3, 1]
    # The estimate needs a contracting transverse scale. It still expands on these slices.
    assert all(rate > 0 for _, rate in values[:4])


def test_same_ratio_as_the_characteristic_probe():
    rows = json.loads((RUNS/"20261226_vortex_characteristic_probe/probe.json").read_text())["reconstructions"]
    row = next(r for r in rows if r["n"] == 128 and r["variant"] == "fine")
    count = list(cells("fine_128").values())[21][0]
    assert 1/count == pytest.approx(row["first_cell_over_disk"], rel=1e-9)
