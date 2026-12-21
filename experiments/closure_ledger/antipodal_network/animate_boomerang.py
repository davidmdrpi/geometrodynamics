"""Build an animated status page for the two-mouth boomerang cycle.

The page replays three things, each from its own archive:

* the effective-model cycle (runs/20261202_two_mouth_boomerang): exterior
  mouths, the optical shortcut arm and the packet's signed momentum;
* the angularly resolved throat of #413 (runs/20261221_boomerang_animation),
  rerun with the #413 solver at its tightest 64-panel setting because the
  #413 archive keeps summaries only;
* the earlier axisymmetric waist of #408 (runs/20261219_nonlinear_waist),
  shown faintly for comparison.

Each cycle event is tagged as computed kinematics, an assumed interaction
rule, or a step the later geometric studies (#402-#413) tested without
deriving. The throat keeps its own clock: no coupling between the throat
and the exterior mouths has been derived.

    python -m experiments.closure_ledger.antipodal_network.animate_boomerang
    python -m experiments.closure_ledger.antipodal_network.animate_boomerang --replay
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
RUNS = ROOT / "experiments" / "closure_ledger" / "runs"
CYCLE = RUNS / "20261202_two_mouth_boomerang"
WAIST = RUNS / "20261219_nonlinear_waist"
TEMPORAL = RUNS / "20261220_temporal_neck"
REPLAY = RUNS / "20261221_boomerang_animation"
OUT = ROOT / "docs" / "boomerang_animation.html"

STATUS = {
    "split": "assumed",
    "A emits": "tested",
    "B reflects": "computed",
    "A catches": "tested",
    "B emits": "tested",
    "A reflects": "computed",
    "B catches": "assumed",
}

# The #413 setting replayed for the throat panel: 64 panels per piece,
# local tolerance 1e-8, switch bracket 1e-6, original step ceiling 0.8.
SETTING = {"n": 64, "tolerance": 1e-8, "bracket": 1e-6, "cap_factor": 0.8, "end": 25}
KEEP = [
    "time",
    "min_r",
    "waist_mean",
    "waist_2",
    "peak",
    "peak_z",
    "peak_angle",
    "work",
    "excess",
]


def vertices() -> list[dict]:
    with open(CYCLE / "vertices.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    return [
        {
            "name": r["vertex"],
            "eta": float(r["eta"]),
            "a": float(r["a"]),
            "chiA": float(r["chi_A"]),
            "chiB": float(r["chi_B"]),
            "pA": float(r["p_A"]),
            "pB": float(r["p_B"]),
            "k": float(r["k"]),
            "mA": float(r["m_A"]),
            "mB": float(r["m_B"]),
            "status": STATUS[r["vertex"]],
        }
        for r in rows
    ]


def velocity(p: float, a: float, m: float) -> float:
    """Conformal velocity dchi/deta of a free mouth."""
    return p / math.sqrt(p * p + a * a * m * m)


def reflections(events: list[dict]) -> list[dict]:
    """Reflector velocity just before each reflection and the packet gain.

    On the first arm the packet moves toward +y and B's port moves with
    B. A port moving against the packet approaches it and amplifies the
    reflected momentum; one moving with the packet recedes and reduces it.
    """
    e = {v["name"]: v for v in events}
    out = []
    for name, prev, who in (
        ("B reflects", "A emits", "B"),
        ("A reflects", "B emits", "A"),
    ):
        before, at = e[prev], e[name]
        v = velocity(before["p" + who], at["a"], before["m" + who])
        k_in, k_out = before["k"], at["k"]
        out.append(
            {
                "event": name,
                "mouth": who,
                "velocity": v,
                "packet_in": k_in,
                "packet_out": k_out,
                "gain": abs(k_out / k_in),
                "approaching": v * k_in < 0,
            }
        )
    return out


def trajectory(events: list[dict]) -> list[list[float]]:
    with open(CYCLE / "trajectory.csv", newline="") as f:
        rows = [
            (float(r["eta"]), float(r["chi_a"]), float(r["chi_b"]))
            for r in csv.DictReader(f)
        ]
    rows += [(e["eta"], e["chiA"], e["chiB"]) for e in events]
    rows.sort()
    return [[round(x, 7) for x in r] for r in rows]


def packet(events: list[dict], d: float) -> list[list[float]]:
    """Breakpoints (eta, y) of the packet on the auxiliary arm.

    The first excursion uses y_A = chi_A, y_B = chi_B + d; the conjugate
    arm exchanges A and B. The packet moves at unit conformal speed.
    """
    e = {v["name"]: v for v in events}
    e0, e2, e3 = e["A emits"]["eta"], e["B reflects"]["eta"], e["A catches"]["eta"]
    e4, e5, e6 = e["B emits"]["eta"], e["A reflects"]["eta"], e["B catches"]["eta"]
    y0 = e["A emits"]["chiA"]
    y2 = y0 + (e2 - e0)
    y3 = y2 - (e3 - e2)
    y4 = e["B emits"]["chiB"]
    y5 = y4 + (e5 - e4)
    y6 = y5 - (e6 - e5)
    return [[e0, y0], [e2, y2], [e3, y3], [e4, y4], [e5, y5], [e6, y6]]


def port_error(events: list[dict], pk: list[list[float]], d: float) -> float:
    """Largest angular miss between the packet and the port it should meet."""
    e = {v["name"]: v for v in events}

    def wrap(x: float) -> float:
        return (x + math.pi) % (2 * math.pi) - math.pi

    checks = [
        (pk[1][1], e["B reflects"]["chiB"] + d),
        (pk[2][1], e["A catches"]["chiA"]),
        (pk[4][1], e["A reflects"]["chiA"] + d),
        (pk[5][1], e["B catches"]["chiB"]),
    ]
    return max(abs(wrap(a - b)) for a, b in checks)


def axisymmetric(name: str) -> list[list[float]]:
    """#408 waist radius history, one row per 0.05."""
    rows = []
    with open(WAIST / name) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t, w = line.split(",")[:2]
            rows.append([round(float(t), 3), round(float(w), 7)])
    return rows


def replay() -> None:
    """Rerun the #413 refined trajectories and archive their histories."""
    import numpy as np

    from . import log_neck as log
    from . import temporal_neck as tn

    REPLAY.mkdir(parents=True, exist_ok=True)
    cols = [tn.FIELDS.index(k) for k in KEEP]
    for fixed, tag in ((False, "N"), (True, "D")):
        rows, code, _ = tn.evolve(
            SETTING["n"],
            fixed,
            log.cn.q.amplitude(fixed, 1),
            end=SETTING["end"],
            tolerance=SETTING["tolerance"],
            bracket=SETTING["bracket"],
            cap_factor=SETTING["cap_factor"],
        )
        if code:
            raise RuntimeError(f"{tag} replay stopped with status {code}")
        np.savetxt(
            REPLAY / f"throat_{tag}.csv",
            rows[:, cols],
            delimiter=",",
            header=",".join(KEEP),
            comments="",
            fmt="%.10g",
        )


def archived_minimum(sector: str) -> float:
    """Minimum radius that #413 archived for the replayed setting."""
    runs = json.loads((TEMPORAL / "temporal.json").read_text())["runs"]
    for r in runs:
        if (
            r["n"] == SETTING["n"]
            and r["sector"] == sector
            and r["tolerance"] == SETTING["tolerance"]
            and r["bracket"] == SETTING["bracket"]
            and r["cap_factor"] == SETTING["cap_factor"]
            and r["target"] == SETTING["end"]
        ):
            return float(r["result"]["minimum_radius"])
    raise KeyError(sector)


def resolved(tag: str, stride: int = 5) -> dict:
    """#413 replay history at every fifth output (spacing 0.05)."""
    with open(REPLAY / f"throat_{tag}.csv", newline="") as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    low = min(rows, key=lambda r: r["min_r"])
    after = [r for r in rows if r["time"] > low["time"]]
    return {
        "rows": [
            [round(r[k], 7) for k in ("time", "min_r", "waist_mean", "waist_2")]
            for r in rows[::stride]
        ],
        "min": low["min_r"],
        "minTime": low["time"],
        "maxAfter": max(r["min_r"] for r in after),
        "archived": archived_minimum(tag),
    }


def data() -> dict:
    result = json.loads((CYCLE / "result.json").read_text())["primary"]
    d = float(result["d"])
    ev = vertices()
    pk = packet(ev, d)
    rest = json.loads((WAIST / "response.json").read_text())["rest"]
    return {
        "d": d,
        "K": float(result["K"]),
        "maxSpeed": float(result["max_mouth_speed"]),
        "split": float(result["launch"][0]),
        "maxKick": max(abs(x) for pair in result["impulses"] for x in pair),
        "events": ev,
        "reflections": reflections(ev),
        "path": trajectory(ev),
        "packet": pk,
        "portError": port_error(ev, pk, d),
        "rest": rest,
        "axisym": {"N": axisymmetric("N_1.csv"), "D": axisymmetric("D_1.csv")},
        "throat": {"N": resolved("N"), "D": resolved("D")},
    }


def build() -> str:
    payload = json.dumps(data(), separators=(",", ":"))
    return TEMPLATE.replace("__DATA__", payload)


TEMPLATE = (Path(__file__).with_name("boomerang_animation.template.html")).read_text()


def main() -> None:
    if "--replay" in sys.argv:
        replay()
    OUT.write_text(build())
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
