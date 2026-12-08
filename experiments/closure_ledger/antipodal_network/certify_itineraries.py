"""Validated contraction for two impulsive orbits. Standard library only."""
from fractions import Fraction
from math import isqrt
import json
from pathlib import Path

S = 10**25
N = 32768
PANELS = 512
OUT = Path(__file__).resolve().parents[1] / "runs/20261205_itinerary_exits"


class I:
    """Closed interval with raw integer endpoints in units of 1/S."""

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("reversed interval")
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = point(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-point(other))

    def __rsub__(self, other):
        return point(other) + (-self)

    def __mul__(self, other):
        b = point(other)
        p = [x*y for x in self.ends() for y in b.ends()]
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = point(other)
        if b.lo <= 0:
            raise ValueError("expected positive divisor")
        return self * I(S*S//b.hi, -(-S*S//b.lo))

    def __rtruediv__(self, other):
        return point(other) / self

    def root(self):
        return I(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def norm(self):
        return max(-self.lo, self.hi)

    def ends(self):
        return [self.lo, self.hi]


def point(x):
    if isinstance(x, I):
        return x
    if not isinstance(x, (int, Fraction, str)):
        raise TypeError("exact input required")
    y = Fraction(x)*S
    return I(y//1, -(-y//1))


def ball(r):
    return I(-r, r)


def atan_inverse(n):
    terms = [Fraction((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(25)]
    return point(sum(terms[:-1])) + ball(point(terms[-1]).norm())


PI = 16*atan_inverse(5) - 4*atan_inverse(239)
K = point("0.025")
RADIUS = S//10**12
# asin(sqrt(.9)) - asin(sqrt(.1)) = 2 atan(1/2).
EXCHANGE = 2*atan_inverse(2)
CASES = {
    "0.5": (point("0.8"), ("2.664655753787167", "3.013136773330661"),
            (("-0.02611535", "2.60022214"), ("0.63679644", "3.18818508"))),
    "0.802": (PI/3, ("1.739549011892246", "1.7786539059183537"),
              (("-0.00513706", "0.92988695"), ("0.54938848", "0.97349953"))),
}


def trig(x, sine=False):
    # Directed Taylor recurrence at midpoint, Lipschitz radius on the real line.
    mid = (x.lo+x.hi)//2
    if not 0 <= mid <= 4*S:
        raise ValueError("outside Taylor domain")
    lo = hi = a = b = mid if sine else S
    sign = -1
    for n in range(2+int(sine), 50, 2):
        d = S*S*n*(n-1)
        a, b = a*mid*mid//d, -(-b*mid*mid//d)
        if sign < 0:
            lo, hi = lo-b, hi-a
        else:
            lo, hi = lo+a, hi+b
        sign = -sign
    # 4^49/49! < 1/S. One unit also covers the sine remainder.
    return I(lo, hi) + ball(x.hi-mid+1)


def scale(x):
    return 1-trig(x)


def speed(x, w):
    y = w*scale(x)
    return 1/(1+y*y).root()


def integral(left, right, w):
    if N % 2 or not (0 < w.lo <= w.hi <= S and left.hi < right.lo):
        raise ValueError("Simpson hypotheses failed")
    h = (right-left)/N
    z = speed(left, w) + speed(right, w)
    for i in range(1, N):
        z += (4 if i % 2 else 2)*speed(left+i*h, w)
    # Cauchy bound on the disk of radius 1/8, see accompanying derivation.
    error = (right-left)*h*h*h*h*196608/180
    return z*h/3 + ball(error.hi)


def derivative(left, right, w):
    # Enclose the w derivative over every panel, including the moving endpoints.
    h = (right-left)/PANELS
    if h.lo <= 0:
        raise ValueError("unordered endpoints")
    z = point(0)
    for i in range(PANELS):
        a = scale(I((left+i*h).lo, (left+(i+1)*h).hi))
        y = w*a
        d = 1+y*y
        z -= y*a/(d*d.root())
    return z*h


def parameters(s, t, birth, v):
    if not (birth.hi < s.lo and s.hi < t.lo and t.hi < PI.lo):
        raise ValueError("event order failed")
    u = scale(s)*v/(1-v*v).root()
    p = u+K+K*(1-v)*u/((1+v)*u+2*v*K)
    a = scale(t)
    h = (u*u+a*a).root()
    m = (1-2*K/(h-u)).root()
    if min(u.lo, m.lo) <= 0:
        raise ValueError("degenerate orbit")
    return u, p, h, m


def residual(s, t, birth, v):
    u, p, _, m = parameters(s, t, birth, v)
    a = integral(birth, t, m/(u+K))
    b = integral(birth, s, 1/p)
    return [a+t+birth-2*s, a+b+integral(s, PI, 1/u)+integral(t, PI, 1/u)-PI]


def jacobian(s, t, birth, v):
    u, p, h, m = parameters(s, t, birth, v)
    us = trig(s, True)*v/(1-v*v).root()
    den = (1+v)*u+2*v*K
    ps = us*(1+2*v*(1-v)*K*K/(den*den))
    factor = K/((h-u)*(h-u)*m)
    ms = factor*(u/h-1)*us
    mt = factor*scale(t)*trig(t, True)/h
    wa, wb, w = m/(u+K), 1/p, 1/u
    aw = derivative(birth, t, wa)
    a_s = aw*(ms-wa*us)/(u+K)
    a_t = aw*mt/(u+K)+speed(t, wa)
    b_s = speed(s, wb)-derivative(birth, s, wb)*ps/(p*p)
    tail_s = -(derivative(s, PI, w)+derivative(t, PI, w))*us/(u*u)-speed(s, w)
    return [[a_s-2, a_t+1], [a_s+b_s+tail_s, a_t-speed(t, w)]]


def verify(key):
    birth, center, matrix = CASES[key]
    v = point(key)
    C = [[point(a), point(b)] for a, b in matrix]
    CENTER = [point(x) for x in center]
    s, t = (x+ball(RADIUS) for x in CENTER)
    if (C[0][0]*C[1][1]-C[0][1]*C[1][0]).hi >= 0:
        raise ValueError("negative determinant required")
    f = residual(*CENTER, birth, v)
    j = jacobian(s, t, birth, v)
    delta = [a*f[0]+b*f[1] for a, b in C]
    r = [[int(i == k)-a*j[0][k]-b*j[1][k] for k in range(2)]
         for i, (a, b) in enumerate(C)]
    q = max(sum(x.norm() for x in row) for row in r)
    eta = max(x.norm() for x in delta)
    image = eta + (q*RADIUS+S-1)//S
    if q >= S or image >= RADIUS:
        raise ValueError("contraction failed")
    # Test optical alignment one minimum exchange time before emission.
    u, p, _, _ = parameters(s, t, birth, v)
    d = s-birth+integral(birth, s, 1/p)
    gap = d-PI+2*integral(t+EXCHANGE/192, PI, 1/u)
    if gap.lo <= 0 or d.lo <= 0 or d.hi >= 2*PI.lo:
        raise ValueError("direct window or forward image failed")
    return dict(units_per_one=S, offset=d.ends(), alignment_margin=gap.ends(),
                exchange_constant=EXCHANGE.ends(), simpson_subintervals=N, derivative_panels=PANELS,
                center=[x.ends() for x in CENTER], radius=RADIUS,
                residual=[x.ends() for x in f], jacobian=[[x.ends() for x in row] for row in j],
                contraction_upper=q, correction_upper=eta, image_radius_upper=image)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/"certificate.json").write_text(json.dumps({k: verify(k) for k in CASES}, indent=2)+"\n")
