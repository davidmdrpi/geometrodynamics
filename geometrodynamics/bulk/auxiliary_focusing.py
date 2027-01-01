"""Positive symmetric-Ricci branch in six dimensions. See docs/auxiliary_focusing.md."""
from dataclasses import dataclass

import numpy as np


def deformation(sigma):
    """Time, plane and sphere eigenvalues of the Ricci derivative, multiplicities 1,2,3."""
    s = np.asarray(sigma)
    if s.shape != (3,) or not np.isfinite(s).all() or min(s) <= 0:
        raise ValueError("positive finite derivative required")
    c = np.exp(np.dot([1, 2, 3], np.log(s))/4)
    return c, c/s


def weights(sigma):
    """Multipliers for auxiliary time, physical time, gravity distance and light distance."""
    c, omega = deformation(sigma)
    z = omega[1]**2/c
    return np.array([z**(1/6), z**(1/6)*np.sqrt(omega[0]),
                     z**(1/3), z**(1/3)*np.sqrt(omega[0]/omega[1])])


@dataclass(frozen=True)
class Sheet:
    length: float
    field: float  # L times absolute coordinate Maxwell F_xy
    inward: float  # -(A+3B)/a_q at the start

    def __post_init__(self):
        values = (self.length, self.field, self.inward)
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("need magnetic flux and a contracting auxiliary sheet")

    @classmethod
    def from_entry(cls, model, event):
        a = model.initial_plane
        return cls(model.matter.length, abs(model.matter.magnetic)*a*a,
                   -event["rates"][3]/event["q_plane"])

    def budgets(self, final=None):
        """Integrated time and coordinate distance ceilings, optionally on a finite segment."""
        if final is not None and (not np.isfinite(final) or final < self.inward):
            raise ValueError("auxiliary expansion increased")
        j = self.inward**(-1/3)
        end = 0. if final is None else final**(-1/3)
        time = 20**(5/6)/4*(j*j-end*end)/self.field**(1/3)
        reach = 4*self.length*(j-end)/self.field**(2/3)
        return np.array([time, time, reach, reach])


def stiff_wall_determinant(d, t):
    """d times the physical rate determinant with only kinetic and sphere flux density."""
    return (d*d*(t*t-2*t-2)+d*(8-2*t)+3*t-8)/(2*t*(d-2))
