"""Continuous integration, high-cutoff checks and sensitivity to force phase."""

import numpy as np

from . import rim_force as r
from .rim_force_probe import orbit, run, save
from .storage_crosscheck import reference


def independent():
    records = []
    for real in (True, False):
        ref = reference(
            orbit(0.802), r.h.balanced(), rtol=1e-11, rim=r.force(64, real_force=real)
        )
        print(real, ref, flush=True)
        records.append({"real_force": real, **ref})
    save("independent", records)


def refine():
    save(
        "refine",
        [
            run(count=n, panels=4096, steps=65536, real_force=True, static=static)
            for static in (False, True)
            for n in (64, 128)
        ],
    )


def phases():
    save("phases", [run(real_force=True, phase=i * np.pi / 8) for i in range(8)])


def quadrature():
    save(
        "quadrature",
        [
            run(count=128, panels=4096, steps=n, real_force=True, phase=np.pi / 2)
            for n in (32768, 65536)
        ],
    )


def response():
    length, k = r.calibration()
    nu, u = r.spectrum(128, 4096)
    dynamic = []
    for s in (0.0, 1.0, 4.0, 16.0):
        direct = r.transfer(s)
        modal = (u**2 / (nu**2 + s * s)).reshape(-1, 2).sum(axis=0)
        dynamic.append({"s": s, "direct": direct.tolist(), "modal": modal.tolist()})
    save(
        "response",
        {
            "length": length,
            "strength": k,
            "static_strength": r.calibration(True)[1],
            "green": r.green().tolist(),
            "couplings": r.force(4).g.tolist(),
            "full_compliance": length * k**2 * r.green().sum(),
            "energy": r.energy_margins(),
            "dynamic": dynamic,
        },
    )


if __name__ == "__main__":
    independent()
    refine()
    phases()
    quadrature()
    response()
