"""Interval characteristic transport on a pair of fixed horizontal lines."""
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from experiments.vortex_continuum import certificate as local

HERE = Path(__file__).resolve().parent
CHECKS = tuple(Q(1, n) for n in (32, 16, 8, 4))
MODES = ("direct", "weighted", "affine")


def build(tmp):
    binary = Path(tmp)/"strip"
    subprocess.run(["g++", "-std=c++20", "-O3", "-ffp-contract=off",
                    str(HERE/"verify.cpp"), "-o", str(binary)], check=True)
    return binary


def initial(binary, data, phase):
    launch = local.launch
    result = launch.verify(binary, data, phase)
    proof = launch.contraction(result["bounds"], phase)
    local.check_launch(proof)
    if proof["image"] >= Q("1.38e-6"):
        raise ValueError("strip initial correction")


def upper(q):
    return -(-q*10**15//1)/10**15


def report(time, y, p, radius, wx, dx, v, fr):
    # q and rate errors relative to the affine predictor with exact lambda.
    # Return to the original #451 order and the polar variables.
    positions = [y[0]+3*y[2], y[1]+3*y[2], y[2], y[3],
                 wx*p[4]/2, y[5]/radius, y[6], y[7]]
    rates = [p[0]+3*p[2], p[1]+3*p[2], p[2], p[3],
             wx*p[4]/radius, p[5]/radius, p[6], p[7]]
    # Also compare with a fully specified predictor at lambda = -.0061.
    # v for the slow components used .0064 in the initial verifier.
    explicit = [speed/64 if i < 6 else 0 for i, speed in enumerate(v)]
    qerr = [e+time*a for e, a in zip(positions, explicit)]
    verr = [e+a for e, a in zip(rates, explicit)]
    # Absolute sum through all omitted even orders, at radius / 8.
    factor = Q(1, 8**10)/(1-Q(1, 64))
    qt = max((radius*x+time*s+e)*factor for x, s, e in zip(dx, v, positions))
    vt = max((s+e)*factor for s, e in zip(v, rates))
    return dict(time=float(time), axis_rate_lower=-upper(-Q(".006")*(-fr)+p[2]),
                explicit_q=list(map(upper, qerr)), explicit_v=list(map(upper, verr)),
                position_tail=upper(qt), rate_tail=upper(vt))


def parse(output, data, phase, width):
    lines = output.splitlines()

    def numbers(line, count):
        a = [Q(float(x)) for x in line.split()]
        if len(a) != count or min(a) < 0:
            raise ValueError("invalid transport record")
        return a

    iw, u, pole, wx = numbers(lines[0], 4)
    residual, dx, v = (numbers(line, 8) for line in lines[1:4])
    radius = Q(width, 1024)
    fr = sum(map(Q, data["launches"][phase]["slow"][2]))
    if fr >= 0:
        raise ValueError("axis direction")
    runs = {(k, mode): [] for k in (14, 15) for mode in (range(3) if width == 16 else [2])}
    stops = {}
    for line in lines[4:]:
        power, mode, rest = line.split(maxsplit=2)
        key = int(power), int(mode)
        if key not in runs or key in stops:
            raise ValueError("unexpected record")
        if rest.startswith("stop "):
            _, tick, reason = rest.split(maxsplit=2)
            if reason not in {"exponential range", "slab bootstrap", "endpoint overflow"}:
                raise ValueError(reason)
            stops[key] = Q(tick), reason
        else:
            t, *bounds = numbers(rest, 17)
            if t != Q(len(runs[key])+1, 256) or bounds[4] != 0:
                raise ValueError("missing checkpoint")
            runs[key].append((t, bounds[:8], bounds[8:]))
    records = []
    for key, rows in sorted(runs.items()):
        power, mode = key
        stop, reason = stops.get(key, (CHECKS[-1], "complete"))
        if not rows or not rows[-1][0] <= stop < rows[-1][0]+Q(1, 256) or stop > CHECKS[-1]:
            raise ValueError("incomplete replay")
        passed = [float(t) for t in CHECKS if t <= stop]
        record = dict(method=MODES[mode], power=power, passed=passed,
                      last_slab_end=float(stop), stop=reason)
        if mode == 2:
            record["bounds"] = [report(t, y, p, radius, wx, dx, v, fr)
                                for t, y, p in rows if t in CHECKS]
        records.append(record)
    return dict(phase=phase, radius=float(radius), inverse_W=float(iw),
                log_slope=float(u), N_over_W=float(pole),
                residual=list(map(float, residual)), runs=records)


def verify(binary, data, phase, width):
    text = subprocess.check_output([binary, str(width)], text=True,
                                   input=local.launch.encode(data, phase))
    return parse(text, data, phase, width)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        launch = local.launch
        data = json.loads((launch.HERE/"data.json").read_text())
        start, binary = launch.build(tmp), build(tmp)
        rows = []
        for phase in (0, 1):
            initial(start, data, phase)
            for width in (16, 24):
                rows.append(verify(binary, data, phase, width))
        print(json.dumps(rows, indent=2, allow_nan=False))
