"""Stricter two-line test from docs/handle_receiver_second_test.md."""

from dataclasses import replace

import numpy as np

from . import handle_receiver as h
from .handle_receiver_probe import local, save, summarize
from .reciprocal_storage import evolve, orbit
from .storage_crosscheck import reference
from .storage_probe import assess


def returns():
    d = h.balanced()
    archive = {"local": local(d), "speeds": {}}
    for speed in (0.802, 0.796, 0.808, 0.799, 0.812):
        row = orbit(speed)

        pair = [evolve(row, d, n) for n in (16384, 32768)]
        result = summarize(pair[-1], row)
        print(speed, assess(pair), result, flush=True)
        archive["speeds"][str(speed)] = {
            "orbit": row,
            "runs": pair,
            "assessment": assess(pair),
            "summary": result,
        }
    save("balanced.json", archive)


def comparisons():
    row = orbit(0.802)
    d = h.balanced()
    w, v = np.linalg.eigh(d.receiver())
    single = replace(d, mix=0)
    cases = {}
    for label, des in {
        "lower": h.lower_line(d),
        "upper": replace(single, bright=w[1], catch=d.catch * abs(v[0, 1])),
        "mix_off": single,
        "mean": replace(single, bright=w.mean()),
        "full_lower": replace(single, bright=w[0]),
        "full_upper": replace(single, bright=w[1]),
        "larger_band": replace(d, hard_span=164, soft_span=100),
    }.items():
        r = evolve(row, des, 32768)
        cases[label] = r
        print(label, summarize(r, row), flush=True)
    save("balanced_controls.json", cases)


def crosscheck():
    ref = reference(orbit(0.802), h.balanced(), rtol=2e-11, normal_modes=True)
    print(ref, flush=True)
    save("balanced_reference.json", ref)


def outside(backward, qa, qb, width=0.08):
    """Exact angular action outside both intervals, modes in descending j order."""
    # A global carrier drops out. For lag k the angular phase is exp(-ikq).
    n = len(backward)
    corr = np.correlate(backward, backward, mode="full")[n - 1 :]
    k = np.arange(1, n)

    def area(center, radius):
        z = np.exp(-1j * k * center) * np.sin(k * radius) / k
        return (radius * corr[0].real + 2 * (corr[1:] @ z).real) / np.pi

    delta = np.angle(np.exp(1j * (qa - qb)))
    near_b = area(qb, width)
    if abs(delta) < 2 * width:
        union = area(qb + delta / 2, width + abs(delta) / 2)
    else:
        union = near_b + area(qa, width)
    return corr[0].real - union, near_b


def history():
    rows = []
    names = ("eta", "source", "hard", "backward", "stored", "A_ratio", "catch_ratio")

    def sample(now, qa, qb, backward, normal):
        if now["eta"] >= 4.25:
            rows.append(
                [
                    *(now[k] for k in names),
                    *abs(normal) ** 2,
                    *outside(backward, qa, qb),
                ]
            )

    evolve(orbit(0.802), h.balanced(), 32768, sample=sample)
    header = ",".join((*names, "lower", "upper", "outside", "near_B"))
    np.savetxt(
        h.OUT / "balanced.csv",
        rows,
        delimiter=",",
        header=header,
        comments="",
        fmt="%.11g",
    )


if __name__ == "__main__":
    h.OUT.mkdir(parents=True, exist_ok=True)
    returns()
    comparisons()
    crosscheck()
    history()
