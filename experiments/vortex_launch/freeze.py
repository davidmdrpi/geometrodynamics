"""Freeze the two fine-grid packet prescriptions as smooth reflection data."""
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.fft import dct

from experiments.closure_ledger.vortex_packet_probe import Packet, setup

HERE = Path(__file__).resolve().parent
DEGREE = 240


def spectrum(field, odd=False, zero=False):
    # Reflect across the equator, then even across the north axis.
    a = dct(np.r_[field, (-1 if odd else 1)*field[::-1]])/(2*len(field))
    a[0] *= .5
    a = a[int(odd):DEGREE+1:2]
    if zero:
        a = a[1:]  # constant is determined exactly at the axis
    return [format(x, ".16e") for x in a]


def freeze():
    p, modes = setup()
    theta = (np.arange(4096)+.5)*np.pi/8192
    ell = theta*(2*p["end"]/np.pi)
    omega = np.pi/(2*p["end"])
    g = p["fields"](ell)
    u = 2*(np.arcsinh(ell/p["b"])/np.arcsinh(p["end"]/p["b"]))**2-1
    base = [spectrum(np.log(g["N"])), spectrum(np.log(g["W"]*omega/np.sin(theta)), zero=True),
            spectrum(np.log(g["R"])), spectrum(g["chi"]-np.pi/2, odd=True),
            spectrum(g["g"]/np.sin(theta))]
    result = []
    for phase, n in enumerate((96, 128)):
        model = Packet(p, n)
        slow = model.modes[0].copy()
        slow[0] -= model.axis(slow)
        velocities = [spectrum(cheb.chebval(u, model.rows[int(o)][-1]@row), odd=o, zero=i == 0)
                      for i, (o, row) in enumerate(zip(model.odd[:6], slow[:6]))]
        # Freeze canonical packet data before the common conformal solve.
        q, v = modes.packet(.01*p["b"]**3, phase*np.pi/2)
        packet = [spectrum(a) for a in (v if phase else q).reshape(2, -1)@modes.basis(u).T]
        result.append(dict(n=n, phase=phase, slow=velocities, packet=packet))
    return dict(end=str(p["end"]), base=base, launches=result)


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=2))
