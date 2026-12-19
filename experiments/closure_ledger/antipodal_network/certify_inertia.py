"""Directed enclosure for the supported surface, independent of the ODE solve."""

import json

from . import certify_converter as scalar
from .certify_itineraries import I, S, point

OUT = scalar.OUT.parent / "20261219_throat_inertia"


def statics():
    """Closed integrals of the translation-projected zero-frequency Green function."""
    L, c = scalar.meridian()
    g = 1 - c * c
    total = c - c * c * c / 3 + g * g * L
    # With u=tanh(s), (u-u^3/3)^2/(1-u^2)^2=(u^2-4+4/(1-u^2)^2)/9.
    band = (c * c * c / 3 - 4 * c + 2 * (c / g + L)) / 9
    neck = (
        g
        * g
        * g
        * g
        * (
            L * L * L / 6
            + L * L * c / (2 * g)
            - L * (1 + c * c) / (4 * g)
            + c / (4 * g)
        )
    )
    return total, total * total / (band + neck), 2 / (L + c / g)


def enclose(x):
    _, c = scalar.meridian()
    g = 1 - c * c
    total, an, ad = statics()
    left, ml = scalar.propagate(x, True, False, transverse=True)
    rows = []
    for fixed, static in [(False, an), (True, ad)]:
        right, mr = scalar.propagate(x, False, fixed, transverse=True)
        a = g * (left + right + 2 * c)
        b = x * g * (ml + mr)
        if not fixed:
            # G_shape = G + 1/(x total), with a negative free-shift pole.
            denom = 1 + a / (x * total)
            b = (b - a * a / (x * total)) / (denom * denom)
            a = a / denom
        rows.append(
            {
                "static": static.ends(),
                "A": a.ends(),
                "B": b.ends(),
                "delta_over_B": ((static - a) / b).ends(),
            }
        )
    return rows


def certificate():
    reference = scalar.certificate()
    z = I(*reference["proper"]["z"])
    rows = enclose(z * z)
    bound = max(r["delta_over_B"][1] for r in rows)
    scalar_lower = max(r["delta_over_B"][0] for r in reference["proper"]["sectors"])
    if bound >= scalar_lower or bound >= point("0.060582").lo:
        raise ArithmeticError("unable to exclude an improved rim bound")
    return {
        "denominator": S,
        "z": z.ends(),
        "sectors": rows,
        "scalar_beta_lower": scalar_lower,
        "joint_extra_inertia_lower": reference["proper"]["extra_inertia_lower"],
    }


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "certificate.json").write_text(json.dumps(certificate(), indent=2) + "\n")
