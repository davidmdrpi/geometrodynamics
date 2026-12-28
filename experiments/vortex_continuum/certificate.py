"""Replay the constrained continuum proof. All gates use exact comparisons."""
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from experiments.vortex_launch import certificate as launch

HERE = Path(__file__).resolve().parent
RADIUS, SPEED, END = Q(41, 2048), 5, Q(1, 256)
DISK = Q(1, 8192)
NAMES = ("S", "w", "r", "chi", "A", "G", "phi", "Pi")


def build(tmp):
    binary = Path(tmp)/"continuum"
    subprocess.run(["g++", "-std=c++20", "-O3", "-ffp-contract=off",
                    str(HERE/"verify.cpp"), "-o", str(binary)], check=True)
    return binary


def majorant(binary, data, phase, radius=RADIUS, speed=SPEED):
    if Q(float(radius)) != radius or Q(float(speed)) != speed:
        raise ValueError("use binary radii")
    run = subprocess.run([binary, str(float(radius)), str(float(speed))], text=True,
                         input=launch.encode(data, phase), capture_output=True)
    if run.returncode:
        raise ValueError(run.stderr.strip())
    rows = [[Q(float(v)) for v in line.split()] for line in run.stdout.splitlines()]
    if (list(map(len, rows)) != [4, 8, 8, 8] or rows[0][0] >= 1
            or any(x < 0 for row in rows for x in row)):
        raise ValueError("wave majorant")
    return rows


def check_launch(proof):
    if not (proof["image"] < Q("2e-6") and proof["lip"] < 1
            and proof["velocity_shift"] < Q("4e-5")
            and Q(".006")**2 < proof["speed2_low"] <= proof["speed2_high"] < Q(".0062")**2):
        raise ValueError("initial hypotheses")


def propagate(data, phase, wave, tiny):
    (ratio, psi, psix, u), H, dx, v = wave
    H0 = tiny[1]
    tau = RADIUS/SPEED
    left = RADIUS-SPEED*END
    if left <= DISK:
        raise ValueError("no disk")
    # Round upwards for display, keeping 15 places after the decimal.
    def upper(q):
        return -(-q*10**15//1)/10**15

    def bounds(i):
        rest = (DISK/left)**10
        position = END**2*H0[i]/2+END**3*H[i]/(6*tau)
        velocity = END*H0[i]+END**2*H[i]/(2*tau)
        # Explicit comparison without knowing psi, u or the compensator:
        # use psi=u=0 and lambda=-.0061, keeping the packet unchanged.
        offset = Q("3.6e-6") if i < 3 else 0
        rate = (v[i]/64 if i < 6 else Q(".000015")*v[i])
        if i < 3:
            rate += Q(".0062")*Q("4e-5")
        return dict(H=upper(H[i]), H0=upper(H0[i]),
                    affine_error=upper(position), velocity_error=upper(velocity),
                    explicit_q_error=upper(offset+END*rate+position),
                    explicit_v_error=upper(rate+velocity),
                    q_tail=upper(rest*(RADIUS*dx[i]+tau*v[i]+tau**2*H[i]/2)),
                    v_tail=upper(rest*(v[i]+tau*H[i])))

    fields = {name: bounds(i) for i, name in enumerate(NAMES)}
    axes = {}
    for i, name in [(1, "w"), (2, "r")]:
        f = sum(map(Q, data["launches"][phase]["slow"][i]))
        initial = Q(".006")*(-f-Q("4e-5"))
        floor = initial-END*H0[i]-END**2*H[i]/(2*tau)
        if floor <= 0:
            raise ValueError("axis rate")
        axes[name] = dict(rate_min=-upper(-floor),
                          log_gain_min=-upper(-END*initial+END**2*H0[i]/2+END**3*H[i]/(6*tau)))
    return dict(phase=phase, through=float(END), radius=float(RADIUS), speed=SPEED,
                disk=float(DISK), image_ratio=upper(ratio), psi=upper(psi),
                psix=upper(psix), u=upper(u), fields=fields, axis=axes)


def verify(initial, binary, data, phase):
    result = launch.verify(initial, data, phase)
    check_launch(launch.contraction(result["bounds"], phase))
    wave = majorant(binary, data, phase)
    # A second, very short diamond sharpens only the constant acceleration term.
    tiny = majorant(binary, data, phase, Q(1, 2**20), 2**32)
    return propagate(data, phase, wave, tiny)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        initial, binary = launch.build(tmp), build(tmp)
        data = json.loads((launch.HERE/"data.json").read_text())
        print(json.dumps([verify(initial, binary, data, phase) for phase in (0, 1)],
                         indent=2, allow_nan=False))
