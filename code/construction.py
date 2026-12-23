"""Exact scalar checks for the product-polynomial construction."""
from fractions import Fraction as F


def need(ok):
    if not ok:
        raise ValueError("invalid construction arithmetic")


def check(data=None):
    if data is None:
        data = [36,14,26]
    need(type(data) is list and all(type(z) is int for z in data))
    need(data == [36,14,26])
    h, j, k = data
    n, B = 2**h, 2**j
    a, gam = F(1,64*B), F(1,2**k)
    J, V = B/a, F(B,2)
    need(a == F(1,2**20) and gam == F(1,4096*B))
    need(J == 2**34 and a >= gam and 7*gam < 1)
    need(3 < 2**2 and 1 + F(3,4) + F(3,4)**2/2 > 2)
    lo, hi = F(h,2), F(3*h,4)
    need(lo == 18 and hi == 27)
    need(lo > 1 and 12*lo+2 <= 14*lo)
    need(2*2*14 == 56 and 56*14 <= 1024)
    need(12//2 == 6 and 6-5 == 1)
    need(V*lo >= 2*56 and V/2 >= 1024+4+1)
    need(1+2+4-2*5 == -3 and J*hi**5 < n**3)
    need(V+1024 <= F(3*B,4) and B*lo**2 >= 8)
    need(F(3,16)+F(1,n)<F(1,2))
    need(4*hi**2/gam <= n**2 and gam < F(1,2))
    need(lo/2 > 1+gam and F(2,n) <= F(1,2))
    need(F(1,2)-F(2,64) >= F(1,4))
    need(4*(3+F(2,64)) <= 16 and 1+2*3 == 7)
    need(3**2*2*16+7 == 295 and B*(9*a+295*gam)<F(1,4))
    need(gam/2 == F(1,2**27) and gam/4 == F(1,2**28))
    need(1+F(1,2**30*n**3)/lo <= F(9,8))
    need(F(8,9)**2 > F(3,4) and F(3,4)/2**28-F(1,2**30)==F(1,2**29))
    need(B**2/J == F(1,64) and F(63,64)/2 >= F(1,4))
    need(4*J == 2**36)
    return True
