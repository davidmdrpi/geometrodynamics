"""Replay the coupled trajectory and prove bounds from the fixed launch inputs."""
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from experiments.vortex_signed import certificate as signed
from . import propose

HERE = Path(__file__).resolve().parent
TIMES = tuple(map(Q, ("1/4", "5/16", "3/8", "7/16", "1/2")))
launch = signed.strip.local.launch


def build(tmp, name):
    binary = Path(tmp)/name
    subprocess.run(["g++", "-std=c++20", "-O3", "-march=native", "-ffp-contract=off",
                    "-fno-math-errno", str(HERE/(name+".cpp")), "-o", str(binary)],
                   check=True)
    return binary


def parse(output, mesh, length):
    """Only accept complete, consecutive traces through a stop or the final slice."""
    lines = iter(output.splitlines())
    for _ in range(2):
        signed.numbers(next(lines).split(), 17)
    result = []
    upper = signed.strip.upper
    for window in (length, length//2):
        if next(lines) != f"window {window}":
            raise ValueError("window")
        for phase in range(2):
            p, tag, *data = next(lines).split()
            if p != str(phase) or tag != "start":
                raise ValueError("launch")
            ham, mom, speed, axis, variation, *data = signed.numbers(data, 28)
            initial, defect = data[:15], data[15:]
            record = dict(mesh=mesh, window=window, phase=phase,
                          constraint=list(map(upper, [ham, mom])), speed_error=upper(speed),
                          reference_axis_lower=-upper(-axis), rate_variation=upper(variation),
                          initial=list(map(upper, initial)), residual=list(map(upper, defect)),
                          bounds=[])
            last = Q(0)
            sign = Q(0)
            for n in range(1, mesh):
                p, tick, *fields = next(lines).split()
                if p != str(phase):
                    raise ValueError("phase")
                if tick == "stop":
                    reason = " ".join(fields[1:])
                    if int(fields[0]) != n or not last or reason not in (
                            "cell bootstrap", "exponential range", "endpoint overflow"):
                        raise ValueError("unexpected failure")
                    record["stop"] = reason
                    break
                t, rate, ref, affine, *peak = [Q(float(x)) for x in fields]
                if (int(tick) != n or not last < t <= TIMES[-1] or len(peak) != 15
                        or min(ref, affine, *peak) < 0):
                    raise ValueError("invalid propagation")
                if rate > 0:
                    sign = t
                for target in TIMES:
                    if last < target <= t:
                        gain = target*axis-ref-initial[10]
                        record["bounds"].append(dict(time=float(target),
                            axis_rate_lower=-upper(-rate), axis_log_gain_lower=-upper(-gain),
                            reference_error=upper(ref), affine_error=upper(affine)))
                last = t
                if t == TIMES[-1]:
                    break
            else:
                raise ValueError("short domain")
            record.update(through=-upper(-last), positive_rate_through=-upper(-sign))
            result.append(record)
    if list(lines):
        raise ValueError("extra records")
    return result


def verify():
    data = propose.DATA
    with TemporaryDirectory() as tmp:
        start = launch.build(tmp)
        for phase in (0, 1):
            signed.strip.initial(start, data, phase)
        encoded = "".join(launch.encode(data, p) for p in (0, 1))
        encoded += "".join(propose.encode(p) for p in (0, 1))
        sample = build(tmp, "verify")
        propagate = build(tmp, "propagate")
        # The sample stream stays paired with its exact polynomial.
        # Never read saved bounds or cached samples as proof inputs.
        check = subprocess.check_output([sample, "3584", "512"], text=True, input=encoded)
        if [len(line.split()) for line in check.splitlines()] != (
                [17, 17]+[5, 15, 8, 8, 8, 8]*2):
            raise ValueError("sample shape")
        results = []
        for mesh, window in signed.MESHES:
            length = window*2
            out = subprocess.check_output([propagate, str(mesh), str(length)],
                                          text=True, input=encoded+check)
            results.extend(parse(out, mesh, length))
        return results


if __name__ == "__main__":
    (HERE/"bounds.json").write_text(json.dumps(verify(), indent=2, allow_nan=False)+"\n")
