"""Homogeneous R² × S³ Einstein–Gauss–Bonnet core in entry proper-time units."""
from dataclasses import dataclass

import numpy as np

from geometrodynamics.waves.vortex_packet import K, MU, pull

LABELS = ("trace", "vector_kinetic", "tensor_kinetic", "scalar_kinetic",
          "vector_gradient", "tensor_gradient", "scalar_gradient")


def constraint(x, y, z, alpha):
    return x+6*y+3*z+12*alpha*(x*z+2*y*y+2*y*z)


def principal(x, y, z, u, v, alpha):
    """Einstein-normalized radial factors for diagonal sectional curvatures."""
    a = 1+12*alpha*z
    b = 1+4*alpha*(2*y+z)
    c = 1+4*alpha*(x+2*y)
    f = 1+4*alpha*(2*v+z)
    g = 1+4*alpha*(u+v+y)
    return np.array([a, b, c, (3*b*b-a*c)/2, f, g, (3*b*f-a*g)/2])


def accelerations(x, y, z, plane, sphere, alpha):
    """Solve the two spatial pressure equations for a''/a and R''/R."""
    a, b, c, d = principal(x, y, z, 0, 0, alpha)[:4]
    e = -plane-3*(y+z)-12*alpha*y*z
    h = -sphere-x-4*y-z-4*alpha*(x*z+2*y*y)
    return (3*b*h-2*c*e)/(4*d), (2*b*e-a*h)/(4*d)


@dataclass(frozen=True)
class Core:
    length: float
    radius: float
    magnetic: float
    F: float
    vacuum: float
    q2: float
    m: float
    h: float
    alpha: float

    @classmethod
    def project(cls, p, data, alpha):
        n, _, radius, chi, flux, _, phi, pi = [float(row[0]) for row in data["positions"]]
        _, a, b, ct, _, _, _, pit = [float(row[0]) for row in data["velocities"]]
        length = n*float(data["T"])
        bg = p["fields"](np.array([p["end"]]))
        vacuum = bg["Lambda"]+p["mass"]**2*p["vev"]**2/8
        model = cls(length, radius, 2*length*flux/n**2, bg["wound"], vacuum,
                    p["q2"], p["mass_vector"], pull(p), alpha)
        # Last variable is Pi'/(m R³) in dimensionless proper time.
        state = np.array([0., 0., a, b, chi, ct, phi, 0., pi,
                          length*pit/(n*model.m*radius**3)])
        density = model.stress(state)[0]
        kinetic = constraint(*model.planes(state), alpha)-density
        if not kinetic > 0:
            raise ValueError("no positive scalar velocity")
        state[7] = np.sqrt(2*kinetic/K)
        return model, state

    def planes(self, state):
        _, r, a, b = state[:4]
        return a*a, a*b, b*b+(self.length/self.radius)**2*np.exp(-2*r)

    def stress(self, state):
        w, r, _, _, chi, ct, phi, pt, pi, electric = state
        radius = self.radius*np.exp(r)
        l2 = self.length**2
        kinetic = (self.F*ct**2+K*pt**2)/2
        vacuum = l2*(self.vacuum+K*MU*phi**2/2)
        sigma = self.F*l2*np.sin(chi)**2/(2*radius**2)
        magnetic = self.magnetic**2*np.exp(-4*w)/2
        wall = l2*(4*self.q2+K*(pi-self.h*phi)**2)/(2*radius**6)
        dual = K*electric**2/2
        return (kinetic+vacuum+3*sigma+magnetic+wall+dual,
                kinetic-vacuum-3*sigma+magnetic-wall+dual,
                kinetic-vacuum-sigma-magnetic+wall-dual)

    def geometry(self, state):
        x, y, z = self.planes(state)
        rho, plane, sphere = self.stress(state)
        u, v = accelerations(x, y, z, plane, sphere, self.alpha)
        factors = principal(x, y, z, u, v, self.alpha)
        curvature = 4*(x*x+6*y*y+3*z*z+2*u*u+3*v*v)
        null = x-u+3*(y-v)
        residual = (constraint(x, y, z, self.alpha)-rho)/rho
        return factors, curvature, null, residual, u, v

    def rhs(self, clock, state):
        """Use minus log spatial volume as clock during contraction."""
        _, r, a, b, chi, ct, phi, pt, pi, electric = state
        volume = 2*a+3*b
        if volume >= 0:
            raise ValueError("volume clock")
        u, v = self.geometry(state)[-2:]
        radius = self.radius*np.exp(r)
        j = pi-self.h*phi
        l2 = self.length**2
        return np.array([a, b, u-a*a, v-b*b,
                         ct, -volume*ct-1.5*l2*np.sin(2*chi)/radius**2,
                         pt, -volume*pt-l2*(MU*phi-self.h*j/radius**6),
                         self.m*radius**3*electric,
                         -2*a*electric-self.m*l2*j/radius**3])/(-volume)


def angular(x, y, z, u, v, alpha):
    """Propagation along a sphere tangent, ordered by plane, mixed, sphere, trace."""
    a, b, c, d, f, g, _ = principal(x, y, z, u, v, alpha)
    h = 1+4*alpha*(2*u+x)
    return np.array([a, b, c, c*d, f, g, h, (4*b*c*g-c*c*f-b*b*h)/2])
