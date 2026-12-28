"""Continuous vortex reversal certificate. Run from the repository root."""
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from geometrodynamics.bulk.vortex_bridge import bridge_margins
from geometrodynamics.bulk.vortex_handoff import certify

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"closure_ledger/runs/20261227_vortex_closed_probe/probe.json"
GRIDS = ((80, 96), (112, 128))
PARAMS = (("2.976083726075489", "1e-13"), (".023664319132398467", "1e-14"),
          ("7.094728915022598", "1e-11"), (".022779176649979804", "1e-13"),
          ("2480888.1301937094", ".00001"), (".000045346663813985004", "1e-16"))


def build(directory):
    binary = Path(directory)/"verify"
    subprocess.run(["g++", "-std=c++20", "-O3", "-ffp-contract=off",
                    str(HERE/"verify.cpp"), "-o", str(binary)], check=True)
    return binary


def box(data):
    """Rational intervals. Constraints are imposed before changing variables."""
    proof = certify(data)
    if proof["lapse"] >= Q("1e-5") or proof["sigma"] >= Q("2e-5"):
        raise ValueError("constraint corrections too large")

    def bounds(x, dx=0):
        return Q(x)-Q(dx), Q(x)+Q(dx)

    q, v = ([[Q(x) for x in r[:5]] for r in data[k]] for k in ("q", "v"))
    yield bounds(q[0][0])
    yield bounds(q[2][0])
    yield bounds(data["T"])
    for x, dx in PARAMS:
        yield bounds(x, dx)
    for i in range(3):
        q[i][0] = 0
    for j in range(5):
        v[2][j] = v[1][j]+(3 if j else 1)*v[2][j]
    for i, row in enumerate(q+v):
        for j, z in enumerate(row):
            extra = Q("1e-5") if i == 8 and j else Q("2e-5") if i == 11 else 0
            yield bounds(z, Q(extra)/6**j)


def closed_core(data):
    """Check the early collar constants and return free polynomials in y for extend()."""
    q, v = ([[Q(x) for x in r] for r in data[k]] for k in ("q", "v"))
    for rows, caps in ((q, (6, 6, 15, 12, 1, 1, 1, 14)), (v, (16, 16, 40, 30, 1, 1, 1, 1))):
        for row, cap in zip(rows, caps):
            if sum(j*j*abs(a)*Q(".02")**(j-1) for j, a in enumerate(row) if j) >= Q(cap, 10000):
                raise ValueError("collar derivative")
    if not (Q(".000074") < Q(data["T"]) < Q(".000075")
            and Q(".0078") < q[0][0] < Q(".008") and q[2][1] > Q(".0014")
            and abs(q[3][0]) < 7 and abs(v[1][0]) < Q(".39")
            and Q("2.60") < -v[1][0]-3*v[2][0] < Q("2.62")
            and abs(v[6][0]) < Q(".009")):
        raise ValueError("early collar geometry")

    def change(rows):
        return [[a/16**j for j, a in enumerate(row)] for row in rows]
    return dict(T=data["T"], positions=change(q), velocities=change(v))


def hull(rows):
    """Permit independent grid/degree spread plus explicit extra slack."""
    for k, entries in enumerate(zip(*(box(r["data"]) for r in rows))):
        lo, hi = min(a for a, b in entries), max(b for a, b in entries)
        pad = 0
        if k in (0, 2):
            pad = hi*Q("1e-7")
        if k >= 9:
            i, n = divmod(k-9, 5)
            if i >= 3 or n:
                pad = Q("1e-8")/6**n
        yield lo-pad, hi+pad


def encode(intervals):
    def endpoint(x, direction):
        return math.nextafter(float(x), direction) if x else 0.
    lines = []
    for a, b in intervals:
        lo, hi = endpoint(a, -math.inf), endpoint(b, math.inf)
        if not Q(lo) <= a <= b <= Q(hi):
            raise ValueError("input conversion")
        lines.append(f"{lo} {hi}\n")
    return "".join(lines)


def verify(binary, rows, phase, power, *, smooth=False):
    text = encode(hull(rows) if len(rows) > 1 else box(rows[0]["data"]))
    args = [binary, str(power), str(phase)] + (["smooth"] if smooth else [])
    out = subprocess.run(args, text=True, input=text,
                         stdout=subprocess.PIPE, check=True).stdout.split()
    result = dict(phase=phase, cases=[[r["n"], r["degree"]] for r in rows],
                  power=power, steps=int(out[0]), xi=float(out[1]),
                  bridge=float(out[2]), bridge_face=out[3], entry=float(out[4]), entry_face=out[5])
    keys = ("turn_R_b", "entry_R_b", "T", "D", "J", "L1", "vw", "vr")
    if len(out) != 6+2*len(keys):
        raise ValueError("unexpected verifier output")
    for j, key in enumerate(keys):
        result[key] = list(map(float, out[6+2*j:8+2*j]))
    return result


def replay(binary):
    if min(bridge_margins().values()) <= 0:
        raise ValueError("higher order test failed")
    rows = json.loads(SOURCE.read_text())["runs"]
    for row in rows:
        closed_core(row["data"])
    for phase, grids in enumerate(GRIDS):
        group = [r for r in rows if r["n"] in grids]
        if sorted((r["n"], r["degree"]) for r in group) != [(n, k) for n in grids for k in (4, 6)]:
            raise ValueError("missing fit")
        for subset in [group]+[[r] for r in group]:
            for power in (5, 6):
                yield verify(binary, subset, phase, power)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        print(json.dumps(list(replay(build(tmp))), indent=2, allow_nan=False))
