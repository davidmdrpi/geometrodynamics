"""Rational contraction test after uniform spatial enclosures on the initial slice."""
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
KEYS = ("length prefix kinetic_prefix kinetic_min kinetic_max packet_min packet_max "
        "residual_mean residual_prefix lapse inverse slope vacuum flux magnetic "
        "hamiltonian linear momentum packet slow time_mix").split()
CAPS = ("1.75 .7 .25 .113 .115 .000004 .0000045 1.8e-8 5.4e-6 "
        "1.01 1.84 2.35 .03 84 29 2e-8 4e-8 4e-8 .000061 .75 12").split()


def contraction(values, phase):
    """All derivative norms are with respect to conformal x. See the derivation."""
    for key, cap in zip(KEYS, CAPS, strict=True):
        value = Q(values[key])
        if value <= 0 or (value < Q(cap) if key.endswith("_min") else value > Q(cap)):
            raise ValueError(key)
    # X bounds the sup norm of (psi/N)'. Use fixed upper roundings
    # for the Lipschitz bounds on psi and psi'.
    X, e = Q("2e-6"), Q("1.001")
    p, d = Q("1.8"), Q("5.5")
    if not (p > Q("1.75")*Q("1.01") and d > Q("1.01")+p*Q("2.35")
            and e*(1-8*p*X) > 1):
        raise ValueError("exponential allowance")
    # The exponent in the momentum integrating factor is a difference.
    prefactor = Q("1.75")*Q("1.01")*Q("1.84")*e
    integrand_lip = Q(".75")*d+e*p
    integrand = Q("1e-8")+integrand_lip*X
    u = prefactor*integrand
    du = prefactor*(integrand_lip+2*p*integrand)
    a = 12*u+10*u**2+e*p*X
    da = (12+20*u)*du+e*p
    # Taylor remainder of the background, gradient square, linear
    # defect and change in the fixed canonical packet energy.
    quadratic = 6*d*d+e*p*p*(2*Q(".03")+4*84+29)
    linear = p*(Q("4e-8")+8*e*Q(".000061"))
    ref = Q((36830, 37545)[phase], 10**9)
    den = Q(".113")-a
    if den <= 0:
        raise ValueError("compensator sign")
    extra = ref*a+(linear+quadratic*X)*X
    dextra = ref*da+linear+2*quadratic*X
    gap = (Q("1.8e-8")+extra)/den
    dgap = (dextra+gap*da)/den
    prefix = Q(".25")+Q(".7")*a
    image = (Q("5.4e-6")+Q(".7")*extra+prefix*gap)/4
    lip = (Q(".7")*(dextra+gap*da)+prefix*dgap)/4
    if gap >= ref or image >= X or lip >= 1:
        raise ValueError("no contraction")
    return dict(image=image, lip=lip, velocity_shift=u, speed2_low=ref-gap, speed2_high=ref+gap)


def encode(data, phase):
    row = data["launches"][phase]
    if row["phase"] != phase or row["n"] != (96, 128)[phase] or (not phase and any(map(Q, row["packet"][1]))):
        raise ValueError("wrong packet")
    fields = data["base"]+row["slow"]+row["packet"]
    if list(map(len, fields)) != [121, 120, 121, 120, 121, 120, 121, 121, 120, 120, 121, 121, 121]:
        raise ValueError("wrong spectra")
    return " ".join([data["end"], str(phase), *sum(fields, [])])+"\n"


def build(tmp):
    binary = Path(tmp)/"initial"
    subprocess.run(["g++", "-std=c++20", "-O3", "-ffp-contract=off",
                    str(HERE/"initial.cpp"), "-o", str(binary)], check=True)
    return binary


def verify(binary, data, phase, cells=2048):
    out = subprocess.check_output([binary, str(cells)], text=True, input=encode(data, phase))
    bounds = dict(zip(KEYS, map(float, out.split()), strict=True))
    proof = contraction(bounds, phase)
    return dict(phase=phase, cells=cells, bounds=bounds, proof={k: float(v) for k, v in proof.items()})


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        binary = build(tmp)
        data = json.loads((HERE/"data.json").read_text())
        print(json.dumps([verify(binary, data, phase) for phase in (0, 1)], indent=2))
