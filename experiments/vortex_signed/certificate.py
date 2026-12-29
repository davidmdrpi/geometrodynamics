"""Replay the two-direction continuum enclosure for both launch phases."""
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from experiments.vortex_strip import certificate as strip

HERE = Path(__file__).resolve().parent
WIDTH = Q(3, 128)
MESHES = ((1024, 80), (1536, 120))
TIMES = tuple(Q(1, n) for n in (32, 24, 16, 8, 4, 2))


def build(tmp, source=HERE):
    binary = Path(tmp)/"signed"
    subprocess.run(["g++", "-std=c++20", "-O3", "-march=native", "-ffp-contract=off",
                    "-fno-math-errno", str(source/"verify.cpp"), "-o", str(binary)], check=True)
    return binary


def numbers(row, count):
    values = [Q(float(x)) for x in row]
    if len(values) != count or min(values) < 0:
        raise ValueError("invalid norm record")
    return values


def report(data, phase, constants, time, linear, nonlinear):
    fr = sum(map(Q, data["launches"][phase]["slow"][2]))
    if fr >= 0:
        raise ValueError("axis direction")
    wx, dx, v = constants[0], constants[1:9], constants[9:]
    total = [x+y for x, y in zip(linear, nonlinear, strict=True)]
    y = total[8:12]+[Q(0)]+total[12:]
    bounds = strip.report(time, y, total[:8], WIDTH, wx, dx, v, fr)
    bounds["linear_r"] = strip.upper(linear[10])
    bounds["nonlinear_r"] = strip.upper(nonlinear[10])
    return bounds


def parse(output, data, mesh, window, times=TIMES):
    lines = output.splitlines()
    constants = [numbers(line.split(), 17) for line in lines[:2]]
    keys = [(phase, signed) for signed in (1, 0) for phase in range(2)]
    runs = {k: dict(phase=k[0], signed=bool(k[1]), bounds=[]) for k in keys}
    prev = {k: (0, Q(0)) for k in keys}
    for line in lines[2:]:
        p, s, tick, *values = line.split()
        k = int(p), int(s)
        if k not in runs or "stop" in runs[k]:
            raise ValueError("unexpected trace")
        run = runs[k]
        step, t = prev[k]
        if tick == "stop":
            reason = " ".join(values[1:])
            if (int(values[0]) != step+1 or step < 1 or
                    reason not in ("cell bootstrap", "exponential range", "endpoint overflow")):
                raise ValueError("unexpected stop")
            run.update(stop=reason, through=float(t))
            continue
        end, *norms = numbers(values, 31)
        if int(tick) != step+1 or end <= t:
            raise ValueError("incomplete characteristic history")
        for target in times:
            if t < target <= end:
                row = report(data, k[0], constants[k[0]], target, norms[:15], norms[15:])
                run["bounds"].append(row)
        prev[k] = int(tick), end
    for key, run in runs.items():
        if "stop" not in run:
            if prev[key][1] < times[-1]:
                raise ValueError("missing endpoint")
            run.update(stop="complete", through=float(prev[key][1]))
    return dict(mesh=mesh, window=window, radius=float(WIDTH), runs=list(runs.values()))


def verify(binary, data, mesh, window):
    encoded = "".join(strip.local.launch.encode(data, p) for p in (0, 1))
    output = subprocess.check_output([binary, str(mesh), str(window)], input=encoded, text=True)
    return parse(output, data, mesh, window)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        launch = strip.local.launch
        data = json.loads((launch.HERE/"data.json").read_text())
        start, binary = launch.build(tmp), build(tmp)
        for phase in range(2):
            strip.initial(start, data, phase)
        rows = [verify(binary, data, *mesh) for mesh in MESHES]
        print(json.dumps(rows, indent=2, allow_nan=False))
