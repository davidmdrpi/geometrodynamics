"""Exploratory check after the registered quarter-duty profile."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np

from .phase_matched_aperture import Profile, wave, OUT


def trial(job):
    count, duty, steps = job
    row = json.loads((wave.geometry.OUT/"geometry.json").read_text())["cases"]["0.802"]
    s = round(abs(row["soft_j"]))
    q = 1024+s
    profile = Profile("array", q, duty=duty)
    # Physical outer edge through the last complete tooth.
    width = (count-1+duty)*np.pi/q
    width = float(np.nextafter(width, np.inf))
    if len(profile.teeth(width)[0]) != count:
        raise ValueError("incomplete array")
    result = wave.evolve(row, steps=steps, width=width, aperture=profile)
    result.update(teeth=count, duty=duty, carrier_abs=float(abs(profile.fourier(q, width))))
    return result


def run():
    jobs = [(count, duty, 16384) for count in (29, 21, 13)
            for duty in (.25, .125, .0625)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(trial, jobs))
        target = wave.K + json.loads((wave.geometry.OUT/"geometry.json").read_text())[
            "cases"]["0.802"]["launch"][1]
        best = min(rows, key=lambda row: abs(row["reunion"]["A_kick"]-target))
        rows.append(pool.submit(trial, (best["teeth"], best["duty"], 32768)).result())
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/"duty.json").write_text(json.dumps(rows, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    run()
