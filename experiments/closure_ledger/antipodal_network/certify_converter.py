"""Outward-rounded carrier test on the one-radian handle, using #400 arithmetic."""

import json
from pathlib import Path

from .certify_itineraries import CASES, I, S, ball, point, scale, trig

OUT = Path(__file__).resolve().parents[1] / "runs/20261219_converter_resonance"
PANELS = 32
ORDER = 28


def meridian():
    # L = atanh(cos 1). The positive remainder is bounded geometrically.
    c = trig(point(1))
    term = c
    length = point(0)
    for i in range(50):
        length += term / (2 * i + 1)
        term *= c * c
    length += I(0, (term / (1 - c * c)).hi)
    if not 0 < length.lo <= length.hi < point("0.61").lo:
        raise ArithmeticError("meridian length outside Taylor proof")
    return length, c


def product(a, b, k):
    return sum(a[i] * b[k - i] for i in range(k + 1))


def evaluate(coeffs, h):
    v = coeffs[-1]
    for x in reversed(coeffs[:-1]):
        v = v * h + x
    return v


def propagate(x, band, fixed, *, transverse=False):
    """Enclose displacement, derivative and integrated mass, end to rim.

    Taylor propagation in the spatial coordinate. Radius-squared is sech²
    on the band and sin⁴(1) cosh² on the neck. See the Cauchy bound in docs.
    """
    length, c = meridian()
    h = length / PANELS
    if not 0 < x.lo <= x.hi <= 196 * S or 8 * h.hi > point("0.16").lo:
        raise ArithmeticError("outside Taylor proof")
    power = point(1)
    for _ in range(ORDER + 1):
        power *= 8 * h
    tail = power / (1 - 8 * h)
    sin2 = 1 - c * c
    w, v, m = point(int(not fixed)), point(int(fixed)), point(0)
    ch, sh = point(1), point(0)
    for _ in range(PANELS):
        # The disk bound on (w,w'/32) is 55 times its initial norm.
        size = point(max(w.norm(), (v / 32).norm())) / S
        e = tail * 55 * size
        em = tail * (point(m.norm()) / S + 1600 * size * size)
        C, D = [ch], [sh]
        for i in range(1, ORDER + 1):
            C.append(D[i - 1] / i)
            D.append(C[i - 1] / i)
        # cosh and sinh are bounded by 2 on these disks.
        ch = evaluate(C, h) + ball((2 * tail).hi)
        sh = evaluate(D, h) + ball((2 * tail).hi)
        den = [product(C, C, k) for k in range(ORDER)]
        if band or transverse:
            rho = [1 / den[0]]
            for k in range(1, ORDER):
                rho.append(-sum(den[i] * rho[k - i] for i in range(1, k + 1)) / den[0])
        # For a transverse shift W = sech(s) X the Jacobi potential
        # is 1 - 2 sech²(s). The mass density for W is still rho².
        if transverse:
            inverse = rho
        if not band:
            rho = [sin2 * sin2 * d for d in den]
        W, V, M, R = [w], [v], [m], []
        for k in range(ORDER):
            R.append(product(rho, W, k))
            W.append(V[k] / (k + 1))
            curvature = 2 * product(inverse, W, k) if transverse else 0
            V.append((W[k] - curvature - x * R[k]) / (k + 1))
            M.append(product(R, W, k) / (k + 1))
        w = evaluate(W, h) + ball(e.hi)
        v = evaluate(V, h) + ball((32 * e).hi)
        m = evaluate(M, h) + ball(em.hi)
    return v * w / (w * w), m / (w * w)


def enclose(x):
    """A is the rim stiffness. B=-x A'. Return raw interval endpoints."""
    _, c = meridian()
    band, band_mass = propagate(x, True, False)
    result = []
    for fixed, static in [(False, 2 * c), (True, c + 1 / c)]:
        neck, neck_mass = propagate(x, False, fixed)
        A = band + neck
        B = x * (band_mass + neck_mass)
        delta = static - A
        result.append(
            {
                "A": A.ends(),
                "B": B.ends(),
                "delta": delta.ends(),
                "delta_over_B": (delta / B).ends(),
            }
        )
    return result


def certificate():
    # Enclose the inherited numerical length, not a physical uncertainty.
    length = I(point("0.0458422137319").lo, point("0.0458422137320").hi)
    t = point(CASES["0.802"][1][0]) + ball(S // 10**12)
    rate = scale(t) * (1 - point("0.802") * point("0.802")).root()
    result = {"denominator": S, "length": length.ends(), "rate": rate.ends()}
    for key, clock, limit in (
        ("proper", rate, "0.07306"),
        ("conformal", point(1), "0.013025"),
    ):
        z = point("202.752") * length / clock
        rows = enclose(z * z)
        bound = max(r["delta_over_B"][1] for r in rows)
        if bound >= point(limit).lo:
            raise ArithmeticError("slope certificate failed")
        for r in rows:
            lo, hi = r["A"]
            if not (hi < 0 or lo > 0 and r["delta"][1] < 0):
                raise ArithmeticError("inconclusive compliance comparison")
        beta = I(0, bound)
        ratio = point("4.002632")
        slope = ratio * ratio / (ratio * ratio - 1)
        if (beta * slope).hi >= S:
            raise ArithmeticError("target slope not excluded")
        b = I(bound, bound)
        # Convexity of -dF/dx transfers the local bound to a finite band.
        width = point("0.02")
        q = ratio * ratio
        secant = q * (q - 1) / ((q - 1) * (q - 1) - width * width)
        mismatch = width * (1 / b - secant)
        result[key] = {
            "matched_band_error_lower": mismatch.lo,
            "free_band_error_lower": (mismatch / (1 + width / b)).lo,
            "z": z.ends(),
            "sectors": rows,
            "equivalent_ratio_upper": (1 / (1 - beta).root()).hi,
            "extra_inertia_lower": ((1 - b * slope) / (1 - b)).lo,
        }
    return result


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "certificate.json").write_text(json.dumps(certificate(), indent=2) + "\n")
