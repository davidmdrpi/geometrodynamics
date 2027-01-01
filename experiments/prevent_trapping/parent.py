"""Evaluate the pressure identity on the old translational cores at entry."""
import numpy as np

from experiments.core_screen.gravity import cases, opening
from geometrodynamics.bulk.palatini_core import Palatini


def entries():
    p, _ = opening.setup()
    for data, eps in cases():
        if eps < 0:
            continue
        model, y = Palatini.project(p, data, eps)
        _, _, omega, ricci, _, _ = model.map(y)
        a, r = y[2:4]
        p_x = -(ricci[0]+3*ricci[2])/2
        inv_radius2 = (model.matter.length/model.matter.radius)**2/omega[2]
        derivative = -p_x-3*inv_radius2-a*a-3*a*r-6*r*r
        da, dr = model.flow(y)[2:4]/np.sqrt(omega[0])
        np.testing.assert_allclose(derivative, da+3*dr, atol=1e-10, rtol=1e-10)
        yield data["grid"], eps, a+3*r, p_x, derivative


if __name__ == "__main__":
    for row in entries():
        print(*map(float, row))
