"""Linear diagnostic only. No assertion of nonlinear solution coverage."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .certificate import HERE, launch, signed


def parse(output):
    rows = []
    cases = product((0, 1), (1, 0), (.125, .25, .5))
    for line, case in zip(output.splitlines()[2:], cases, strict=True):
        phase, initial, time, r, rate = map(float, line.split())
        if (phase, initial, time) != case or min(r, rate) <= 0:
            raise ValueError("wrong linear diagnostic")
        rows.append(dict(phase=int(phase), input="launch" if initial else "residual",
                         time=time, log_radius=signed.strip.upper(Q(r)),
                         rate=signed.strip.upper(Q(rate))))
    return dict(mesh=1024, window=80, linear_only=rows)


if __name__ == "__main__":
    data = json.loads((launch.HERE/"data.json").read_text())
    with TemporaryDirectory() as tmp:
        start = launch.build(tmp)
        for phase in range(2):
            signed.strip.initial(start, data, phase)
        binary = Path(tmp)/"budget"
        subprocess.run(["g++", "-std=c++20", "-O3", "-march=native", "-ffp-contract=off",
                        "-fno-math-errno", str(HERE/"budget.cpp"), "-o", str(binary)], check=True)
        encoded = "".join(launch.encode(data, p) for p in (0, 1))
        out = subprocess.check_output([binary, "1024", "80"], input=encoded, text=True)
        print(json.dumps(parse(out), indent=2, allow_nan=False))
