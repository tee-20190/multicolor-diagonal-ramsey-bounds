"""Independent interval recount of triangular off-diagonal supports."""
from root_bounds import Band, require, log, exp

UNIT = 10**8


def decode(row, n):
    require(type(row) is list and len(row) == n)
    require(all(type(j) is int and 0 < j <= 10*UNIT for j in row))
    return [Band(j)/UNIT for j in row]


def divergence(p, z):
    q = 1-(1-p)*(1-z)
    return q*log(q/p)+(1-q)*log((1-q)/(1-p))


def level(a, H, M, v, y, z):
    rem = exp(-M)+exp(-a)
    require(rem < 1 and 0 < rem)
    require(v < 1 and y < 1 and z < 1)
    A = -log(v)
    require(H < A)
    # Cross multiply by A-H, retaining only H and A.
    require(H*log((1-rem)/v) > (A-H)*(y/z-y-log(1-y)))
    gain = log(y)+(1-z)*(1-y)
    tax = divergence(1-rem, z)-log(1-v)
    require((A-H)*gain-H*tax > A*log(rem))


def offcentre(T, D, p, data):
    a, H, M, v, y, z, w, t = decode(data, 8)
    level(a, H, M, v, y, z)
    require(w < 1 and t < 1 and p < 1 and a+log(p) > 0)
    J = (w/t-w-log(1-w))/(a+log(p))
    require(J > 0)
    fee = J*divergence(p, t) - (1-w)*(1-t)
    require(exp(fee-D+J*(a+H-D)) + exp(fee-T+J*(M-T)) < w)


def slab(T, D, p, data, left, right):
    row = decode(data, 14)
    halves = (row[:7], row[7:])
    u, delta = T, D
    for a, H, M, J, v, y, z in halves:
        level(a, H, M, v, y, z)
        require(5*J.hi <= 11)
        u += J*(T-M)
        delta += J*(D-a-H)
    require(delta > 0 and u > 0)
    for offset in (left, right):
        costs, income, saving = [], [], -u
        for side, (a, _, _, J, _, _, _) in zip((1, -1), halves):
            x = p+Band(side*offset)/1000
            require(100*x > 27 and x < 1)
            costs.append(J*divergence(x, Band(32135)/100000))
            income.append(J*(a+log(x)))
            saving += J*divergence(x, Band(53349)/100000)
        lhs = exp(costs[0]-income[1])+exp(costs[1]-income[0])
        require(100000*lhs + 90873*exp(saving) < 85090)


def check(data):
    require(type(data) is list and len(data) == 24)
    splits = (0, 14, 32, 56, 84, 110)
    for j, packet in enumerate(data):
        require(type(packet) is list and len(packet) == 4)
        T, D = decode(packet[:2], 2)
        require(packet[0] == (30+j)*UNIT//20)
        rows, high = packet[2:]
        require(type(rows) is list and len(rows) == 5)
        p = (1-exp(-T))/2
        offcentre(T, D, p+Band(11)/100, high)
        for line, l, h in zip(rows, splits, splits[1:]):
            slab(T, D, p, line, l, h)
    return True
