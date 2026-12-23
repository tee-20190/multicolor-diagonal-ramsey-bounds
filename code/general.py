"""Scalar inequalities in GENERAL.md, via rational substitution."""
from fractions import Fraction as Q


def need(value):
    if not value:
        raise ValueError("general constants")


def check(data=None):
    if data is None:
        data = [10**7, 600, 4*10**7]
    need(type(data) is list and all(type(x) is int for x in data))
    need(data == [10**7, 600, 4*10**7])
    G, c, loss = data
    need(loss == 4*G and Q(3, 2)**7 > 2**4)
    need(2*loss == 80000000)
    gamma_max = Q(1, 4*G)
    need(gamma_max/2 < Q(1, 1000))
    need(Q(3, 4)*Q(4, 7) - Q(1, 1000) > Q(2, 5))
    need(6*(Q(6, 5)+1) == Q(66, 5) < 14)
    need(Q(5*G, 6) < G < 2**24)
    need(27*c*gamma_max < 1)
    need(3*Q(6, 5)**2 < 5)
    need(Q(2, 5) > Q(16*14, c))
    need(Q(6, 5)/2 < Q(2, 3))
    need(8 - 2 - 8*Q(2, 3) > 0)
    need(40*Q(3, 4)**2 == Q(45, 2))
    need(Q(45*c*c, 2*G) == Q(81, 100))
    need(Q(8*c, 2*G) < Q(1, 100))
    need(Q(81, 100)+Q(1, 100) < 1)
    return True
