"""Enclose the neck part of the energy bound uniformly in the scalar bias."""

import json

from . import certify_converter as scalar
from .certify_itineraries import I, S, point

OUT = scalar.OUT.parent / "20261219_distributed_traction"


def certificate():
    z = I(*scalar.certificate()["proper"]["z"])
    x = z * z
    L, c = scalar.meridian()
    width = point(1) / 8
    # Cauchy bound for a linear ramp at the rim, including background mixing.
    d = 1 / width + (1 + x + 4) * width / 3
    if not (width.hi < L.lo and d.hi < 17 * S):
        raise ArithmeticError("band estimate failed")
    rows = []
    for fixed, static in ((False, 2 * c), (True, c + 1 / c)):
        a, m = scalar.propagate(x, False, fixed)
        energy = a + 2 * x * m
        # -F <= E_band/4 + (17 + static - a)|v_rim|^2
        # E >= E_band + (energy - static)|v_rim|^2
        margin = (energy - static) / 4 - (17 + static - a)
        if margin.lo <= 0 or (energy - static).lo <= 0:
            raise ArithmeticError("neck margin not positive")
        rows.append(
            {
                "waist": "D" if fixed else "N",
                "neck_flux": a.ends(),
                "neck_energy": energy.ends(),
                "static": static.ends(),
                "margin": margin.ends(),
            }
        )
    return {
        "denominator": S,
        "z": z.ends(),
        "ramp_bound": d.ends(),
        "sectors": rows,
        "minimum_slope": "5/2",
    }


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "certificate.json").write_text(json.dumps(certificate(), indent=2) + "\n")
