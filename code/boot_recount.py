"""One-colour profile, independently reconstructed with integer coordinates."""
from fractions import Fraction as Q
from root_bounds import require, log, exp

M = 10**10


def nodes(data):
    """Return pairs with x scaled by M and height by M squared."""
    require(type(data) is list and len(data) == 3)
    A, S, rows = data
    require(type(A) is type(S) is int and min(A,S)>0 and type(rows) is list)
    path = [(0, A*M), (M//50, A*M+S*(M//50))]
    for row in rows:
        require(type(row) is list and len(row) == 7)
        require(all(type(a) is int and a>0 for a in row))
        x, y = path[-1]
        t, s = row[:2]
        require(x < t <= 10*M)
        path.append((t, y+s*(t-x)))
    require(path[-1][0] == 10*M)
    return path


def page(path, p, k):
    if exp(Q(-p,M)) + exp(Q(-k,M)) < 1:
        return
    d = log(Q(11,10)).hi
    require(k > M*d and p+10*k > M*(log(11).hi+10*d))
    require(max(v-k*u for u,v in path) <= p*M)


def cell(row, endpoints):
    _, s, J, P, K, y, z = (Q(x,M) for x in row)
    require(y<1 and z<1)
    p = 1 - exp(-s).hi
    require(0 < p < 1)
    x = 1-(1-p)*(1-z)
    require(J*(P-log(1/p).hi) > log(1/(1-y)).hi + y/z-y)
    D = x*log(x/p).hi+(1-x)*log(1-z).hi
    B = log(1/y).hi - (1-y)*(1-z)+J*D
    for t, v in endpoints:
        require((1+J)*v > M*M*J*P + M*t*(J*K+B))


def check(data):
    path = nodes(data)
    A, S, rows = data
    require(exp(Q(-A,M))+exp(Q(-S,M)) < 1)
    for i, row in enumerate(rows,1):
        page(path, row[3], row[4])
        cell(row, path[i:i+2])
    return True
