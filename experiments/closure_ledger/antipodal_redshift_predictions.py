"""Frozen predictions for docs/antipodal_redshift_prereg.md.

Every number here follows from the scale factor and the emitted spectrum alone.
Nothing is evolved: the redshift branch predicts E_phys(absorb)/E_phys(emit) = a_e/a_a,
the E0 branch predicts 1, and for minimal coupling the adiabatic (WKB) prediction for
E_ad(absorb)/E_ad(emit) is the spectrum-weighted omega_a/omega_e.
"""
import json
from pathlib import Path

import numpy as np

from .antipodal_redshift import Packet, scale, wkb_energy_ratio

OUT = Path(__file__).resolve().parent / "runs/20261130_antipodal_redshift/frozen_predictions.json"

EMISSION = {"pi/4": np.pi / 4, "pi/3": np.pi / 3, "pi/2": np.pi / 2, "2pi/3": 2 * np.pi / 3}
DIMENSIONS = (3, 4)
COUPLINGS = ("conformal", "minimal")
GATED = dict(k0=12, width=3.0, nmax=64)          # adiabatic packet: gated
LOW = dict(k0=2, width=1.0, nmax=24)             # low-frequency packet: reported, not gated
CHECK = dict(nmax=96, rtol=1e-10)                # numerics variants on every gated case

TOL = dict(
    conformal_identity=1e-9,     # G1
    conformal_cap=1e-8,          # G2
    action=0.01,                 # G3a
    wkb=0.005,                   # G3b
    excluded=1e-8,               # G3c
    branch=0.10,                 # G4
    numerics=1e-7,               # N
)


def predictions():
    rows = []
    for name, eta_e in EMISSION.items():
        a_e, a_a = scale(eta_e), scale(eta_e + np.pi)
        for d in DIMENSIONS:
            for coupling in COUPLINGS:
                for label, spec in (("gated", GATED), ("low", LOW)):
                    packet = Packet(d, spec["k0"], spec["width"], spec["nmax"])
                    rows.append(dict(
                        emission=name, eta_e=eta_e, d=d, coupling=coupling, packet=label, **spec,
                        redshift_branch=a_e / a_a, E0_branch=1.0,
                        wkb_E_ad_ratio=(wkb_energy_ratio(packet, eta_e, eta_e + np.pi, coupling)
                                        if coupling == "minimal" else 1.0)))
    return dict(tolerances=TOL, gated_packet=GATED, low_packet=LOW, numerics=CHECK, rows=rows)


if __name__ == "__main__":
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(predictions(), indent=1) + "\n")
    print(OUT)
