"""J-odd shooting and two independent forward arms with no homogeneous input."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import full_history as history
from . import history_shoot as shoot

OUT = history.OUT.parent / "20261219_source_only"
M = 2 * history.m
RATIO = 4.002632
GRIDS = (49152, 65536, 98304, 131072, 196608, 262144)


def radiation(x):
    """The unknowns are the odd quadratures and two absolute bank phases."""
    if np.shape(x) != (M + 2,) or not np.isfinite(x).all():
        raise ValueError("expected one real number per signed mode and two phases")
    return np.r_[x[:M], np.zeros(M)]


def initial(x):
    return history.state(radiation(x), x[-2:])


def shot(x, n, ratio=RATIO):
    s = history.start(radiation(x), x[-2:])
    pole = history.prep.spring(history.d, ratio)
    mid, kick = shoot.run(s, n, resonator=pole, impulse=True)
    return np.r_[shoot.res(mid), kick]


def weights(steps):
    """Evaluate the polynomial in squared step size at step size zero."""
    return np.array(
        [np.prod([1 / (1 - (q / n) ** 2) for q in steps if n != q]) for n in steps]
    )


def extrapolate(x, steps=GRIDS, ratio=RATIO):
    return weights(steps) @ np.array([shot(x, n, ratio) for n in steps])


def square(residual):
    # Only odd field, antipodal separation and mass. Leave both momenta out.
    return np.r_[residual[: M + 1], residual[M + 3]]


def diagnostics(z):
    return {
        "odd_norm": np.linalg.norm(z[:M]),
        "antipode": z[M] / 20,
        "converter_target_error": z[M + 1] / 40,
        "bank_target_error": z[M + 2] / 40,
        "mass_error": (1 - history.m0) * z[M + 3],
        "auxiliary_velocity": np.linalg.norm(z[M + 4 : M + 6]),
        "soft_ratio_expansion": -z[-1] / history.row["launch"][1],
    }


def interpolate(samples, ratio, bracket):
    """Use the first angle as a local coordinate through a turn in pole ratio.

    Each row gives a solved state and the corresponding pole ratio. Interpolate
    all variables on the same nodes. Always recheck with the actual dynamics.
    """
    nodes = samples[:, -3]
    if (
        not np.all(np.diff(nodes) > 0)
        or not nodes[0] <= bracket[0] < bracket[1] <= nodes[-1]
    ):
        raise ValueError("use an ordered branch with an internal bracket")

    def at(t):
        weights = np.array(
            [np.prod([(t - u) / (v - u) for u in nodes if u != v]) for v in nodes]
        )
        return weights @ samples

    phase = brentq(lambda t: at(t)[-1] - ratio, *bracket, xtol=1e-14)
    return at(phase)[:-1]


def replay(x, tol, ratio=RATIO):
    pole = history.prep.spring(history.d, ratio)
    return history.replay(radiation(x), tol, phases=x[-2:], resonator=pole)


def report(x, arms, ratio=RATIO):
    pole = history.prep.spring(history.d, ratio)
    r, _ = history.describe(*arms, resonator=pole)
    turn = r["turn_errors"]
    r["birth_angles"] = x[-2:].tolist()
    r["ratio"] = ratio
    r["turn_momenta"] = arms[0][1][-1].p.tolist()
    r["homogeneous_max"] = (
        np.max(
            abs(
                np.exp(-1j * abs(history.signed) * history.T) * arms[0][1][0].field
                + np.exp(1j * abs(history.signed) * history.T) * arms[1][1][-1].field
            )
        )
        / 2
    )
    r["predicted_momentum_match"] = bool(
        max(
            *(turn[k] for k in ("physical_q", "physical_p", "mass", "field")),
            *r["terminal_errors"].values(),
            r["homogeneous_max"],
        )
        < 1e-6
    )
    r["original_momentum_match"] = bool(
        r["predicted_momentum_match"] and turn["prepared_p"] < 1e-6
    )
    r["previous_extra_conditions_match"] = bool(
        max(turn["auxiliary"], r["birth"]["max_port"]) < 1e-6
    )
    # The old matching_pass includes zero auxiliary velocity. Separate it from
    # the original momentum test and the two-time gluing equations.
    del r["matching_pass"]
    return r


def load(folder=OUT):
    return np.loadtxt(folder / "states.csv", delimiter=",").T


def controls(folder=OUT):
    first, second, coarse, strict, waves = load(folder)
    result = {
        "original_targets_trial_8192": diagnostics(shot(strict, 8192, 4.0)),
        "original_square_20480": diagnostics(shot(coarse, 20480, 4.0)),
        "original_square_refined": diagnostics(extrapolate(coarse, ratio=4.0)),
        "original_field_only": diagnostics(extrapolate(waves, ratio=4.0)),
    }
    for key, x in zip(("left", "right"), (first, second)):
        rows = np.array([shot(x, n) for n in GRIDS])
        result[key] = {
            "four_grids": diagnostics(weights(GRIDS[:4]) @ rows[:4]),
            "five_grids": diagnostics(weights(GRIDS[:5]) @ rows[:5]),
            "six_grids": diagnostics(weights(GRIDS) @ rows),
            "original_pole_same_input": diagnostics(extrapolate(x, ratio=4.0)),
        }
    return result


def save_trace(folder, arms):
    rows = []
    pole = history.prep.spring(history.d, RATIO)
    for times, states, _, _ in arms:
        for time, s in zip(times, states, strict=True):
            budget = history.budget(time, s, pole)
            rows.append(
                [
                    time,
                    *[
                        budget[k] / budget["action"]
                        for k in ("hard", "soft", "field", "auxiliary")
                    ],
                ]
            )
    np.savetxt(
        folder / "shares.csv",
        rows,
        delimiter=",",
        fmt="%.11g",
        header="eta,hard,soft,field,auxiliary",
    )


def save(folder, name, result):
    (folder / (name + ".json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--split", action="store_true", help="also run the C++ split controls"
    )
    parser.add_argument("--folder", type=Path, default=OUT)
    args = parser.parse_args()
    if args.split:
        save(args.folder, "controls", controls(args.folder))
    for key, x in zip(("left", "right"), load(args.folder)[:2]):
        arms = replay(x, 1e-13)
        save(args.folder, key, report(x, arms))
        if key == "left":
            save_trace(args.folder, arms)
