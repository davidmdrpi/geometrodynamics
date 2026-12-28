"""Small binary64 interval kernel for the incoming-wave certificate only."""
from math import factorial
import numpy as np


def up(x):
    return np.nextafter(x, np.inf)


def down(x):
    return np.nextafter(x, -np.inf)


def box(x):
    return x if isinstance(x, Box) else Box(x)


class Box:
    __array_priority__ = 1000

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=float)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=float)

    def __getitem__(self, i):
        return Box(self.lo[i], self.hi[i])

    def mag(self):
        return np.maximum(abs(self.lo), abs(self.hi))

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        y = box(other)
        return Box(down(self.lo+y.lo), up(self.hi+y.hi))

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-box(other))

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        y = box(other)
        a, b, c, d = self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi
        return Box(down(np.minimum(np.minimum(a, b), np.minimum(c, d))),
                   up(np.maximum(np.maximum(a, b), np.maximum(c, d))))

    __rmul__ = __mul__

    def reciprocal(self):
        if np.any((self.lo <= 0) & (self.hi >= 0)):
            raise ArithmeticError("division across zero")
        return Box(down(1/self.hi), up(1/self.lo))

    def __truediv__(self, other):
        return self*box(other).reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal()*other

    def __pow__(self, power):
        if power == 1:
            return self
        if power == 2:
            return self*self
        if power == 6:
            cube = self*self*self
            return cube*cube
        raise ValueError("unsupported power")

    def expm1(self):
        if np.any(self.mag() > .125):
            raise ArithmeticError("outside local exponential bound")
        # exp(1/8) / (8^14 14!) < 4e-24.
        y = Box(1.)
        for k in range(13, 1, -1):
            y = 1+self*y/k
        return self*y+Box(-4.e-24, 4.e-24)

    def exp(self):
        return 1+self.expm1()

    def trig(self, odd):
        if np.any(self.mag() > 4.):
            raise ArithmeticError("outside local trigonometric bound")
        # Taylor at zero evaluated at the left endpoint, then |slope| <= 1.
        x = Box(self.lo)
        y = Box(0.)
        for k in range(34+odd, odd-1, -2):
            fac = float(factorial(k))
            # Through 20! the denominator is exactly representable.
            coeff = Box(1.)/fac if k <= 20 else Box(down(fac), up(fac)).reciprocal()
            y = coeff-x*x*y
        radius = up(up(self.hi-self.lo)+2.e-19)
        return (x*y if odd else y)+Box(-radius, radius)

    def sin(self):
        return self.trig(1)

    def cos(self):
        return self.trig(0)


def product(a, b):
    """Enclose batched matrix products. Requires ordinary IEEE dot products."""
    a, b = box(a), box(b)
    if a.lo.shape[-1] > 2048:
        raise ValueError("dot product too long")
    # Expand about lower endpoints. At most 4096 roundings per dot,
    # gamma_4096 < 5e-13. Include errors in the absolute sums themselves.
    z = a.lo@b.lo
    variation = up(up(a.hi-a.lo)@b.mag()+abs(a.lo)@up(b.hi-b.lo))
    pad = up(up(1.000000001*variation+1.e-10*(abs(a.lo)@abs(b.lo)))+1.e-300)
    return Box(down(z-pad), up(z+pad))


def mv(a, b):
    return product(a, box(b)[..., None])[..., 0]


def transpose(a):
    a = box(a)
    return Box(a.lo.swapaxes(-1, -2), a.hi.swapaxes(-1, -2))


def total(a):
    """Upper bound on a sum of nonnegative binary64 numbers."""
    if a.shape[-1] > 2048 or np.any(a < 0):
        raise ValueError("invalid reduction")
    return up(1.000000001*a.sum(axis=-1))


def norm(a):
    x = box(a).mag()
    return up(np.sqrt(total(up(x*x))))
