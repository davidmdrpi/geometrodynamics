"""Exploratory #457 check of the leading slow velocity contribution at 2T."""
import json
from pathlib import Path

import numpy as np

from geometrodynamics.waves.vortex_packet import Packet
from .exchange import CASES, prepare


def estimate(case):
    p, modes = prepare(case)
    rows = []
    for n in (48, 60):
        m = Packet(p, n)
        omega = m.freq[0]
        angle = 2*modes.time*omega
        if not 0 < angle < np.pi/2:
            raise ValueError("2T is past the first quarter period")
        # Left eigenvector projection, normalized to unit equatorial log circle.
        _, v = m.launch(modes, .001*p['b']**3, 0., 1)
        speed = (m.project@v.ravel())[0]
        circle = speed*np.sin(angle)/omega
        rows.append(dict(n=n, slow_period=2*np.pi/omega, fraction=angle/(2*np.pi),
                         speed=speed, circle=circle, tip=circle*(m.tip[2]@m.modes[0, 2])))
    return dict(flux=case[0], T=modes.time, rows=rows)


if __name__ == "__main__":
    path = Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(list(map(estimate, CASES)), indent=2, allow_nan=False)+'\n')
