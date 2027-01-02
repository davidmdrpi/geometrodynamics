"""Rational enclosure for the polar launch at H=0. No evolution samples."""
from fractions import Fraction as F
from math import factorial


def bounds(n=256):
    """Bound the two eigenvalues of Hess(f) + f(1-u²/2) on 0 <= z <= 1."""
    if n < 32:
        raise ValueError("subdivide the unit interval")
    z = [F(i, n) for i in range(n+1)]
    lower, upper = [F(0)], [F(0)]
    k = []
    # pi in (3.14159, 3.14160). Unit Lipschitz constant and degree 16.
    err = F(1, 100000)+F(22, 7)**17/factorial(17)+F(11, 7*n)
    for l, r in zip(z, z[1:]):
        x = F(314159, 100000)*(l+r)/2
        cos = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(9))
        center = F(4, 5)-F(19, 20)*cos
        delta = F(19, 20)*err
        lo, hi = max(F(0), abs(center)-delta)**2/2, (abs(center)+delta)**2/2
        k.append(1-hi)
        lower.append(lower[-1]+(1+lo)/n)
        upper.append(upper[-1]+(1+hi)/n)

    # I = integral from 0 to z of (1+u²/2) is increasing.
    # L = 2 integral from z to 1 of I is decreasing.
    length = F(0)
    radial, angular = [], []
    for i in reversed(range(n)):
        l, r = z[i:i+2]
        length += 2*upper[i+1]/n
        # f=1-.30 z²+.05 z⁴, f' decreasing, f'' <= 0.
        def lapse(t):
            return 1-F(3, 10)*t*t+t**4/20

        base = min(k[i]*lapse(l), k[i]*lapse(r))
        angle = base+(3*l-l**3)*lower[i]/5
        angular.append(angle)
        radial.append(angle-3*(1-l*l)*length/5)
    return min(radial), min(angular)


if __name__ == "__main__":
    print("Outward lower bounds, rounded down to multiples of 1/10000")
    for value in bounds():
        print(F(value*10000//1, 10000))
