"""The registered test of the kept action: the numbers in the protocol."""

import functools
import math
import re
from pathlib import Path

import pytest

from experiments.closure_ledger import kept_action_probe as probe
from geometrodynamics.bulk.smooth_neck import GRAVITY
from geometrodynamics.waves.flux_exchange import MovingNeck
from geometrodynamics.waves.free_volume import FreeVolume

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL = (DOCS / "kept_action_prereg.md").read_text()
RAISED = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


@functools.lru_cache(None)
def design(neck):
    return probe.design(*neck)


def numbers(text):
    return [float(x) for x in re.findall(r"-?\d+\.?\d*", text.replace("−", "-"))]


def powers(text):
    """Numbers such as 10⁻⁶ and −1.6·10⁻⁶"""
    found = re.findall(r"(?:(-?[\d.]+)·)?10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", text.replace("−", "-"))
    return [float(x or 1) * 10.0 ** int(n.translate(RAISED)) for x, n in found]


# ---- the protocol ----------------------------------------------------------------------------------------------------

def test_the_protocol_names_the_necks_of_the_probe():
    text = " ".join(PROTOCOL.split())
    rows = [[numbers(x) for x in line.split("|")[2:-1]] for line in PROTOCOL.splitlines()
            if re.match(r"\| [ABC] \|", line)]
    assert len(rows) == 3
    for ((b,), (flux,), (mass,), (size,), (trips,), slowness, shares), neck in zip(rows, probe.NECKS):
        x = design(neck)
        assert (b, flux) == neck
        assert (mass, size) == (round(x["mass"], 4), round(x["crossing"], 3))
        assert trips == round(x["exchange_time"] / x["round_trip"], 1)
        expected = [x["slowness_for_b3"] / math.sqrt(J) for J in (probe.SMALL, probe.MIDDLE, probe.LARGE)]
        assert slowness == pytest.approx(expected, abs=5.1e-3)
        assert shares == pytest.approx([1 - math.exp(-n) for n in expected], abs=5.1e-4)
    assert "it already contains {:.0f}, {:.0f} and {:.0f}% of the detector".format(
        *(100 * design(neck)["detector_in_the_packet"] for neck in probe.NECKS)) in text
    assert "at a = {:.2f}, {:.2f} and {:.2f}. If".format(*(design(n)["next_crossing"] for n in probe.NECKS)) in text
    waves = [w / (2 * i + 1.5) - 1 for n in probe.NECKS for x in design(n)["waves_times_size"].values()
             for i, w in enumerate(x)]
    assert 0 < min(waves) and max(waves) == pytest.approx(0.02, abs=1e-3) and "at every size, within 2%." in text
    (b, flux), (wide, other) = probe.BREATHING
    assert f"D with b = {b} and q²/b⁴ = {flux}, and E with b = {wide} and q²/b⁴ = {other}." in text
    necks = [MovingNeck(*neck, waves=24, swings=8, forms=20) for neck in probe.BREATHING]
    assert max(abs(math.sqrt(s.swing[0]) / (2 * s.frequency) - 1) for s in necks) < 3e-4 and "within 0.03%" in text


def test_the_protocol_has_the_limits_of_the_probe():
    text, limit = " ".join(PROTOCOL.split()), probe.LIMITS
    gates = {x[:2]: x for x in text.split("## Gates")[1].split("## Predictions")[0].split("- **")[1:]}
    rows = [line.split("|")[1:3] for line in PROTOCOL.split("## Predictions")[1].splitlines() if line[:1] == "|"]
    told = {(name.strip() or "control"): numbers(x.replace("1 − e", "")) for name, x in rows[2:]}
    assert powers(gates["G1"]) == [limit["G1"]] and f"by less than {limit['G2']}:" in gates["G2"]
    assert f"within {100 * limit['G3']:.0f}%." in gates["G3"] and powers(gates["G4"]) == [limit["G4"]]
    assert told["P1"] == [probe.SMALL, 14, 20, 20, limit["P1_first"], 50, limit["P1_half"]]
    assert "at least half of the energy wJ" in text and limit["P1_breathing"] == 0.5
    assert told["P2"] == [probe.SMALL, limit["P2"], limit["P2_detector"]]
    assert told["control"] == [probe.TINY, *limit["P2_held"], 2]
    assert told["P3"] == [limit["P3"]] and "| P3 | J = b³:" in text and probe.LARGE == 1
    assert told["P4"] == [10, probe.MIDDLE, limit["P4"]]
    assert sorted(probe.OTHER_MASSES.values()) == pytest.approx([0.9 * probe.LIGHTER, 1.1 * probe.LIGHTER])
    shares = [round(1 - math.exp(-n), 3) for n in probe.SLOWNESS]
    assert told["P5"] == [probe.TINY, *probe.SLOWNESS, *shares, limit["P5"]]
    assert told["P6"] == [probe.MIDDLE, 4, probe.TURN, probe.TURN, limit["P6"], probe.ABOVE, 1, limit["P6_back"]]
    assert told["P7"] == [probe.MIDDLE, probe.FAR, limit["P7_time"], limit["P7_left"], limit["P7_next"]]
    assert told["P8"] == [2, 3, 100 * limit["P8"]] and len(told) == 9
    assert f"from a = {probe.WINDOW[0]} to the end of the run at a = {probe.WINDOW[1]:.0f}, unless" in text
    assert f"is {probe.LIGHTER} times the one that the last test would have tuned" in text


def test_how_well_the_volume_has_to_be_balanced():
    part = " ".join(PROTOCOL.split("**That an empty volume is balanced.**")[1].split("\n- **")[0].split())
    bounds, faster = [], []
    for neck in probe.NECKS:
        x, s = design(neck), FreeVolume(*neck, detuned=probe.LIGHTER)
        most = (x["speed_for_slowness_1"] / 4) ** 2                               # square of the speed for slowness 4
        packet = GRAVITY * s.frequency * probe.SMALL * neck[0] ** 3 / (4 * x["crossing"] ** 2)
        missing = 6 / GRAVITY * s.neck["outer"] ** 4 / 4                          # density times volume of a small ball
        bounds += [-packet, most - packet]
        faster.append(math.sqrt(GRAVITY * missing / (4 * x["crossing"] ** 2) / most))
    assert powers(part) == pytest.approx(bounds, rel=0.05)
    assert "that are about {:.0f}, {:.0f} and {:.0f} times too high for Γ = 4".format(*faster) in part
