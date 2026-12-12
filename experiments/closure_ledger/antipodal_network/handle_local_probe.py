"""Replay the frozen expanded-band and single-line candidates."""

from dataclasses import replace

from . import handle_receiver as h
from .handle_receiver_probe import local, save, summarize
from .reciprocal_storage import evolve, orbit
from .storage_probe import assess


def run():
    d = h.localized()
    candidates = {"doublet": d, "lower": h.lower_line(d)}
    archive = {"local": local(d), "speeds": {}}
    for speed in (0.802, 0.799, 0.812):
        row = orbit(speed)
        cases = {"orbit": row}
        for label, des in candidates.items():
            pair = [evolve(row, des, n) for n in (16384, 32768)]
            result = summarize(pair[-1], row)
            print(speed, label, assess(pair), result, flush=True)
            cases[label] = {"runs": pair, "assessment": assess(pair), "summary": result}
        archive["speeds"][str(speed)] = cases
    save("localized.json", archive)


def controls():
    row = orbit(0.802)
    d = h.localized()
    _, _, w, u = h.geometry()
    primary = h.design(h.matrix(w, u))
    cases = {}
    for name, des in {
        "A_off": replace(d, convert=0, hard_shift=0, soft_shift=0),
        "catch_off": replace(d, catch=0),
        "mix_off": replace(d, mix=0),
        "original_scale": h.design(primary.receiver(), d),
        "larger_band": replace(d, hard_span=164, soft_span=100),
        "primary_lower": h.lower_line(primary),
        "primary_upper": replace(
            primary, bright=w[1], mix=0, catch=primary.catch * u[1] / (u @ u) ** 0.5
        ),
        "primary_mix_off": replace(primary, mix=0),
    }.items():
        r = evolve(row, des, 32768)
        cases[name] = r
        print(name, summarize(r, row), flush=True)
    save("controls.json", cases)


def references():
    from .storage_crosscheck import reference

    _, _, w, u = h.geometry()
    results = {}
    for name, des in [
        ("localized", h.localized()),
        ("primary", h.design(h.matrix(w, u))),
    ]:
        results[name] = reference(orbit(0.802), des, rtol=2e-11, normal_modes=True)
        print(name, results[name], flush=True)
    save("reference.json", results)


if __name__ == "__main__":
    run()
    controls()
    references()
