"""Passive angular weights carried by the recoiling reflector of #400."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import distributed_return as wave

OUT = Path(__file__).resolve().parents[1] / "runs/20261208_phase_matched_aperture"
WIDTH = .08


@dataclass(frozen=True)
class Profile:
    shape: str
    q: int = 0
    phase: float = 0.
    duty: float = .25

    def teeth(self, width):
        period = 2*np.pi/self.q
        if not 0 < self.duty <= 1:
            raise ValueError("expected duty in (0, 1]")
        half = period*self.duty/2
        n = int(np.floor((width-half)/period))
        if n < 0:
            raise ValueError("no complete tooth")
        return period*np.arange(-n, n+1), half

    def fourier(self, diff, width=WIDTH):
        """Normalized integral of exp(i*diff*x) against the angular density."""
        d = np.asarray(diff)
        if self.shape == "point":
            return np.ones_like(d, dtype=float)
        if self.shape == "array":
            centers, half = self.teeth(width)
            # Symmetric finite geometric sum, including its removable poles.
            result = np.ones_like(d, dtype=float)
            for x in centers[centers > 0]:
                result += 2*np.cos(d*x)
            return np.sinc(d*half/np.pi)*result/len(centers)

        def box(y):
            return np.sinc(y*width/np.pi)

        if self.shape == "uniform":
            return box(d)
        if self.shape != "cosine":
            raise ValueError(self.shape)
        plus, minus = box(d+self.q), box(d-self.q)
        c = np.cos(self.phase)
        # Use a real matrix for the exactly even cases.
        result = box(d)+.5*c*(plus+minus)
        if self.phase % np.pi:
            result = result+.5j*np.sin(self.phase)*(plus-minus)
        return result/(1+c*box(self.q))

    def matrix(self, j, weights, width):
        # Lookup one coefficient per integer harmonic, including both signs.
        d = j[None, :]-j[:, None]
        limit = int(np.max(d))
        coeff = self.fourier(np.arange(-limit, limit+1), width)
        return np.outer(weights, weights)*coeff[d+limit]

    def __call__(self, j, weights, width):
        values, vectors = eigh(self.matrix(j, weights, width))
        if values[0] < -1e-12:
            raise ValueError("non-passive aperture")
        keep = values > 1e-13
        return values[keep], np.ascontiguousarray(vectors[:, keep].conj().T, dtype=complex)


def profiles(s):
    q = 1024+s
    return {
        "uniform": Profile("uniform"),
        "point": Profile("point"),
        "matched": Profile("cosine", q),
        "quarter": Profile("cosine", q, np.pi/2),
        "opposite": Profile("cosine", q, np.pi),
        "three_quarters": Profile("cosine", q, 3*np.pi/2),
        "below": Profile("cosine", q-79),
        "above": Profile("cosine", q+79),
        "forward": Profile("cosine", 1024-s),
        "array": Profile("array", q),
    }


def run_case(job):
    orbit, name, mode, steps = job
    row = json.loads((wave.geometry.OUT/"geometry.json").read_text())["cases"][orbit]
    s = round(abs(row["soft_j"]))
    profile = profiles(s)[name]
    width = 0. if profile.shape == "point" else WIDTH
    result = wave.evolve(row, steps=steps, width=width, aperture=profile,
                         strength=0 if mode == "no_A" else 384,
                         catch=0 if mode == "no_catch" else 192)
    result.update(orbit=orbit, profile=name, mode=mode, q=profile.q, phase=profile.phase,
                  carrier_abs=float(abs(profile.fourier(1024+s))),
                  forward_abs=float(abs(profile.fourier(1024-s))))
    if profile.shape == "array":
        result["teeth"] = len(profile.teeth(WIDTH)[0])

    return result


def run(workers=4):
    primary = list(profiles(111))
    subset = ["uniform", "matched", "array"]
    jobs = [("0.802", name, "on", 16384) for name in primary]
    jobs += [("0.5", name, "on", 16384) for name in subset]
    jobs += [("0.802", name, "no_catch", 16384) for name in subset]
    jobs += [("0.802", "matched", "no_A", 16384)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(run_case, jobs))
        best = max(rows[:len(primary)], key=lambda row: row["reunion"]["stored"])
        refine = list(dict.fromkeys(["matched", "array", best["profile"]]))
        rows.extend(pool.map(run_case, [("0.802", name, "on", 32768) for name in refine]))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/"result.json").write_text(json.dumps(rows, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    run()
