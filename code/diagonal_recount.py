"""Second traversal of the degree regions using exact barycentric subdivision."""
from fractions import Fraction as F
from root_bounds import Band, require, log, exp

D = F(298054,100000)
U, V = F(4409,10000), F(243,1000)
THETA, CAP = F(31,100), F(730,1000)
UNIT = 10**8


def gain(p, t):
    q = (1-t)*(1-p)
    return (1-q)*log((1-q)/p)+q*log(q/(1-p))


def book(row_index, supports):
    require(type(row_index) is int and 30 <= row_index <= 53)
    row = supports[row_index-30]
    require(type(row) is list and len(row) == 4)
    require(all(type(x) is int and 0 < x <= 10*UNIT for x in row[:2]))
    require(20*row[0] == row_index*UNIT)
    return F(row_index, 20), F(row[1], UNIT)


def high(fields, surface):
    k, m, n = fields
    require(all(type(t) is int and 0 < t < UNIT for t in (m, n)))
    y, z = F(m, UNIT), F(n, UNIT)
    slope, intercept = book(k, surface)
    cost = slope+log(U)
    require(cost > 0)
    C = (y/z-y)-log(1-y)
    fee = log(2/y)-(1-y)*(1-z)
    # Clear the weight denominator using the exact defining equation.
    require(C*(slope+intercept-D+2*gain(U, z)) < cost*(D-2*fee))


def leaf(record, corners, surface):
    m = len(corners)
    require(len(record) == 2*m)
    require(all(type(v) is int and 0 < v <= 340000000 for v in record[m:]))
    t, h = zip(*(book(i, surface) for i in record[:m]))
    w = [F(v, UNIT) for v in record[m:]]
    inactive = D*(1+sum(w))-sum(w[j]*(t[j]+h[j]) for j in range(m))
    require(inactive > 0)
    theta, limit = (THETA, CAP) if m == 3 else (F(19884, 10**5), F(68812, 10**5))
    for v in corners:
        require(min(v) > F(27-m, 100) and max(v) < 1)
        fees = [factor*gain(p, theta) for factor, p in zip(w, v)]
        common = sum(fees)
        mass = sum(exp(-fees[i]-w[i]*(log(v[i])+t[i])) for i in range(m))
        total = mass*exp(common)
        if m == 2:
            tax = sum(j*gain(p, F(386825, 10**6)) for j, p in zip(w, v))
            total += F(760652, 10**6)*exp(tax-inactive)
        require(total < limit)


def check(data, surface):
    require(type(data) is list and len(data) == 6)
    require(type(surface) is list and len(surface) == 24)
    high(data[:3], surface)
    center = (F(1, 3),)*3
    a = (U, (1-U)/2, (1-U)/2)
    b = (U, 1-U-V, V)
    c = ((1-V)/2, (1-V)/2, V)
    regions = [(c[:2], b[:2]), (center, a, b), (center, b, c)]
    require(0 < V < center[0] < c[0] < U < 1-2*V)
    queue = [(n,r,0) for n,r in zip(data[3:], regions)]
    while queue:
        node, cell, depth = queue.pop()
        require(type(node) is list and depth < 20)
        if len(node) != 3:
            leaf(node, cell, surface)
            continue
        i, left, right = node
        require(type(i) is int and 0 <= i < len(cell))
        ordered = cell[i:]+cell[:i]
        middle = tuple((x+y)/2 for x, y in zip(*ordered[:2]))
        for child, side in [(right, 0), (left, 1)]:
            halves = tuple(middle if k == side else x for k, x in enumerate(ordered))
            queue.append((child, halves, depth+1))
    require(D < F(29806,10000) and exp(F(29806,10000)) < F(197,10))
    return True
