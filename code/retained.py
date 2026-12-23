"""First check of the stacked profile witnesses, in exact arithmetic."""
from fractions import Fraction as R

M = 10**15
N = 180
U = 10**36


def need(t, message='retained profile rejected'):
    if not t:
        raise ValueError(message)


def exp_bound(x, upper=True):
    """One side of exp(-x), summing positive terms before inversion."""
    need(0 <= x <= 12)
    a, b = x.numerator, x.denominator
    term = total = U
    for i in range(1, 101):
        term = term*a//(i*b)
        total += term
    return R(U, total if upper else total + 100000000)


def atanh_sum(x):
    z = (x-1)/(x+1)
    need(0 <= z <= R(1, 3))
    a, b = z.numerator, z.denominator
    term = U*a//b
    total = 0
    for k in range(1, 80, 2):
        total += term//k
        term = term*a*a//(b*b)
    return R(2*total, U)


LOG2 = atanh_sum(R(2))


def ln(x, upper=True):
    need(R(1, 10**6) <= x <= 10**6)
    shift = 0
    while x < 1:
        x *= 2
        shift -= 1
    while x > 2:
        x /= 2
        shift += 1
    return atanh_sum(x)+shift*LOG2+R(10000 if upper else -10000, U)


def pivot(h, row):
    s, x, P, L, p, y, z, K, W, Q = (R(j, M) for j in row)
    need(0 < x < 1 and 0 < p < 1 and 0 < y < 1 and 0 < z < 1)
    need(h*p+exp_bound(s) < 1)
    need(exp_bound(P)+exp_bound(K) < exp_bound(L, False))
    need(h > 1 or (W == 0 and L == 0))
    J = x/(1-x)
    need(-ln(p, False)+(-ln(1-y, False)+y*(1-z)/z)/J < P)
    D = (p+(1-p)*z)*ln(1+(1-p)*z/p)+(1-p)*(1-z)*ln(1-z)
    B = -ln(y, False)-(1-y)*(1-z)+J*D
    need((h-1)*exp_bound(W)+exp_bound(Q) < exp_bound(B, False))


def check(data):
    need(type(data) is list and len(data) == 4)
    prev = [(0, 0)]
    for h, stage in enumerate(data, 1):
        need(type(stage) is list and len(stage) == N*(5-h)-8)
        for j, row in enumerate(stage):
            need(type(row) is list and len(row) == (10 if j else 2))
            need(all(type(v) is int and 0 <= v <= 12*M for v in row))
        A, T = stage[0]
        need(h*exp_bound(R(A, h*M))+exp_bound(R(T, M)) < 1)
        values = [(0, N*A), (9, N*A+9*T)]
        for j, row in enumerate(stage[1:], 10):
            pivot(h, row)
            s, x, P, L, _, _, _, K, W, Q = row
            intercept = max(f-L*t for t, f in prev)
            b = x*(intercept+N*P)+(M-x)*N*(h-1)*W
            m = x*K+(M-x)*Q
            values.append((j, values[-1][1]+s))
            for t, f in values[-2:]:
                need(b+t*m < M*f, f'profile {h}, cell ending {j}/{N}, site {t}')
        if h >= 3:
            need(values[N-8][1] == {3: 985502622919100188, 4: 1446030039856607826}[h])
            cap, base = {3: (54751, R(2387, 10)), 4: (80336, R(3083))}[h]
            need(R(values[N-8][1], M*N) < R(cap, 10000) < ln(base, False))
        prev = values
    return True
