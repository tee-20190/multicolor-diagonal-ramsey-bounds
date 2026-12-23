"""Directed bounds for logarithms and exponentials."""
from fractions import Fraction as F
from functools import lru_cache

U = 10**24

def require(test):
    if not test:
        raise ValueError("invalid witness or insufficient slack")

def unpack(row, n):
    require(type(row) is list and len(row) == n)
    require(all(type(i) is int and abs(i) <= 10**9 for i in row))
    return [F(i, 10**8) for i in row]

def up(x):
    return F(-(-x*U // 1), U)

@lru_cache(None)
def ex(x, upper=True):
    require(-16 <= x <= 16)
    x = F(x)
    a, b = abs(x.numerator), x.denominator*32
    t = total = U
    for k in range(1, 26):
        t = t*a//(b*k)
        total += t
    lo, hi = total, total+60
    for k in range(5):
        lo, hi = lo*lo//U, (hi*hi+U-1)//U
    if x < 0:
        lo, hi = U*U//hi, (U*U+lo-1)//lo
    return F(hi if upper else lo, U)

def core(x):
    z = (x-1)/(x+1)
    a,b = z.numerator,z.denominator
    t = U*a//b
    s = 0
    for k in range(1, 61, 2):
        s += t//k
        t = t*a*a//(b*b)
    return 2*s

L2 = core(F(2))

@lru_cache(None)
def ln(x, upper=True):
    require(F(1,1024) <= x <= 1024)
    x = F(x)
    k = x.numerator.bit_length()-x.denominator.bit_length()
    x *= F(2)**(-k)
    if x < 1:
        x *= 2
        k -= 1
    require(1 <= x <= 2)
    return F(core(x)+k*L2+(3000 if upper else -3000),U)

@lru_cache(None)
def K(p,t):
    require(0 < p < 1 and 0 < t < 1)
    return up((p+(1-p)*t)*ln(1-t+t/p)+(1-p)*(1-t)*ln(1-t))

def B(p,y,z,J):
    require(0 < y < 1 and J > 0)
    return up(-ln(y,False)-(1-z)*(1-y)+J*K(p,z))

def weight(p,a,w,t):
    require(0 < w < 1 and 0 < t < 1 and a+ln(p,False) > 0)
    return up((-ln(1-w,False)+w*(1-t)/t)/(a+ln(p,False)))
