"""Signed spatial forcing and its matched uniform-load control."""
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from experiments.vortex_signed import certificate as signed

HERE = Path(__file__).resolve().parent
EXTRA = (Q(1, 15), Q(9, 32), Q(3, 10))
TIMES = tuple(sorted((*signed.TIMES, Q(5, 16), Q(3, 8), *EXTRA)))
MESHES = ((256, 20), *signed.MESHES, (1024, 160), (1536, 240))
launch = signed.strip.local.launch


def parse(output, data, mesh, window):
    result = signed.parse(output, data, mesh, window, TIMES)
    for run in result["runs"]:
        run["forcing"] = "resolved" if run.pop("signed") else "uniform"
    return result


def verify(binary, data, mesh, window):
    encoded = "".join(launch.encode(data, p) for p in (0, 1))
    output = subprocess.check_output([binary, str(mesh), str(window)], input=encoded, text=True)
    return parse(output, data, mesh, window)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        data = json.loads((launch.HERE/"data.json").read_text())
        start, binary = launch.build(tmp), signed.build(tmp, HERE)
        for phase in range(2):
            signed.strip.initial(start, data, phase)
        rows = [verify(binary, data, *mesh) for mesh in MESHES]
        print(json.dumps(rows, indent=2, allow_nan=False))
