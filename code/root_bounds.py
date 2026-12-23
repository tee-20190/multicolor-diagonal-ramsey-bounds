"""Rational intervals. Repeated square roots and powers, with no series."""
from math import isqrt
from fractions import Fraction as Q

BITS = 80
N = 1 << BITS
S = 10**60


def require(flag):
    if not flag:
        raise ValueError("interval test failed")


def as_interval(x):
    return x if isinstance(x, Band) else Band(x)


class Band:
    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = self.lo if b is None else Q(b)
        require(self.lo <= self.hi)

    def __neg__(self):
        return Band(-self.hi, -self.lo)

    def __add__(self, other):
        y = as_interval(other)
        return Band(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = as_interval(other)
        points = [x*z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return Band(min(points), max(points))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = as_interval(other)
        require(y.lo > 0)
        return self * Band(1/y.hi, 1/y.lo)

    def __rtruediv__(self, other):
        return as_interval(other) / self

    def __lt__(self, other):
        return self.hi < as_interval(other).lo

    def __gt__(self, other):
        return self.lo > as_interval(other).hi


def log(x):
    """Bracket x**(1/N) by [a/S,b/S], then integrate 1/t from 1."""
    v = as_interval(x)
    require(v.lo > 0)
    a, b = (S*v.lo)//1, -((-S*v.hi)//1)
    for _ in range(BITS):
        a = isqrt(a*S)
        b = 1+isqrt(b*S-1)
    require(a > 0)
    return Band(Q(N*(a-S), a), Q(N*(b-S), S))


def exp(x):
    """(1+x/N)**N <= exp(x) <= 1/(1-x/N)**N for |x|<N."""
    v = as_interval(x)
    require(-100 < v and v < 100)
    a = (S*(1+v.lo/N))//1
    b = (S*(1-v.hi/N))//1
    for _ in range(BITS):
        a, b = a*a//S, b*b//S
    require(b > 0)
    return Band(Q(a, S), Q(S, b))
