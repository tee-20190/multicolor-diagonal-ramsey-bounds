"""Independent polynomial proof with Bernstein coefficients and a convex chord."""
from fractions import Fraction as R
from math import factorial

UNIT = 10**33


def lower(u):
    """Downwards approximation to (1+u/2^40)^(2^40)."""
    m = UNIT + u.numerator*UNIT//(u.denominator << 40)
    if m <= 0:
        raise ValueError('range')
    for _ in range(40):
        m = m*m//UNIT
    return R(m, UNIT)


def tangent(g, beta, K):
    lo, hi = R(-24), g
    for i in range(22):
        c = (lo+hi)/2
        if beta**2*lower(c) < 2*K*(g-c):
            lo = c
        else:
            hi = c
    return lo, lower(lo)


def passes(F, left, right):
    """Degree-18 order test comparing F against a linear function."""
    if F[0] >= left or F[-1] >= right:
        return False
    return all(18*c < (18-i)*left+i*right for i, c in enumerate(F))


def proof(row):
    theta, t, h, A, B, b, C = [R(i, 10**8) for i in row]
    C += R(1, 10**5)
    a, beta = (1+theta)/2, 1-theta
    if not (0 < C < 1 and R(1, 10) < A < 1 and R(1, 4) < B < 1):
        raise ValueError('polynomial')
    if not (0 < b <= R(4, 25) and R(99, 500) <= theta < 1):
        raise ValueError('tilt')
    if not (R(3, 20) <= t < 1 and R(3, 4) <= h <= 1):
        raise ValueError('tail')
    if 4*10**24 <= 3**18*factorial(18):
        raise ValueError('negative tail')

    def weight(s):
        return B*(1+b*s/16)**16

    if R(3, 4)*lower(R(192, 5)) <= C+256*A+weight(256)*2**14:
        raise ValueError('positive tail')
    todo = [(R(-100), R(-8), 0), (R(-8), R(256), 0)]
    while todo:
        L, H, depth = todo.pop()
        if depth >= 22:
            raise ValueError('subdivision')
        mid = (L+H)/2
        v, w = 1+b*L/16, 1+b*H/16
        k = [B*v**(16-i)*w**i for i in range(17)] + [0, 0]
        F = []
        for i in range(19):
            j = 18-i
            square = (j*(j-1)*k[i]*L**2 + 2*i*j*k[i-1]*L*H + i*(i-1)*k[i-2]*H**2)
            F.append(C+A*(j*L+i*H)/18+square/(4*18*17))
        if H <= -8:
            success = passes(F, 0, 0)
        else:
            u, q = tangent(a*mid, beta, weight(mid))
            def first(s):
                return q*(1+a*s-u)-(q*beta)**2/(4*weight(s))
            r = h*lower(t*mid)
            success = (passes(F, first(L), first(H)) and
                       passes(F, r*(1+t*(L-mid)), r*(1+t*(H-mid))))
        if not success:
            todo.extend([(L, mid, depth+1), (mid, H, depth+1)])


def check(data):
    if type(data) is not list or len(data) != 2:
        raise ValueError('profile list')
    required = [[32135000, 53349000, 90873000, 85090000],
                [19884000, 38682500, 76065200, 68812000]]
    for row, parameters in zip(data, required):
        if type(row) is not list or len(row) != 7 or any(type(v) is not int for v in row):
            raise ValueError('shape')
        if [row[i] for i in (0, 1, 2, 6)] != parameters:
            raise ValueError('score parameters')
        proof(row)
    return True
