"""Endpoint and constant checks for the recursive obstruction."""
from fractions import Fraction as Q


def require(ok):
    if not ok:
        raise ValueError("barrier scalar verification")


def check(data=None):
    if data is None:
        data = [36, 14]
    require(type(data) is list and all(type(j) is int for j in data))
    require(data == [36, 14])
    t, a = data
    n, c = 2**t, 2**a
    lo, hi = t * Q(1, 2), t * Q(3, 4)
    require(3 < 2**2 and 1 + Q(3, 4) + Q(3, 4)**2/2 > 2)
    require(lo == 18 and hi == 27 and t >= 32)
    require(Q(1, 2) - Q(2, n) >= Q(1, 4))
    require(1 + lo + Q(8, n**2) <= 3*lo)
    require((c-2)*hi/n < 1 and Q(c-2, 2)-4 > 1000)
    require(1000*hi < n)
    require(t % 4 == 0 and 2**(t//4) > 17*hi > 4)
    require(80000*hi < 2**(3*t//4))
    require(8*(1+3**6) < 10**4)
    require(144*hi**2 < n)
    require(Q(6, 2) * 2**4 == 48)
    require(48*3+Q(64, n)/lo < 200)
    require(Q(3, 4)-Q(1, 2)-Q(1, 8) == Q(1, 8))
    require(Q(3, 32)-Q(1, t) >= Q(1, 16))
    require(8*8*2 == 128 and 8*8*4 == 8*16*2 == 256)
    require(2**(t//2) >= 256 and c+1+n <= 3*n)
    require(c >= 24*256)
    # One entropy projection. Here p=1/n.
    root = 2**(t//2)
    require(2**48 == 2**34*c and root**2 == n)
    require(5**2 > 18 and Q(3, 2*n) + Q(5, 2**24) < Q(1, 512))
    require(Q(3, 2*root)+Q(5, 2**17) < 1)
    require(192*hi**2 < root and root >= 4)
    require(4*hi/n < Q(1, 2))
    require(8**2*10**4 == 2*320000)
    require(Q(9, 2)*6 == 27 and 320000*4*27 < 2**26)
    require(4*2**26 < 2**48 and n**2 > 2**29*hi**2)
    require(2**26*(hi/n/2**34+hi**3/n**2) < Q(1, 4))
    require(2**48*n > 8 and n**4 > 8)
    return True
