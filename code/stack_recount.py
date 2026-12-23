"""Independent iterative traversal with directed square-root and power bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from root_bounds import log, exp, require
from stack_pages import BASE, pages, PROFILES


def number(u):
    require(type(u) is int and 0 <= u)
    return Q(u, BASE)


@lru_cache(30000)
def log_upper(z):
    return Q(-(-log(z).hi*10**22//1), 10**22)


@lru_cache(30000)
def fee(p, t):
    mass = 1-(1-p)*(1-t)
    return mass*log_upper(mass/p)+(1-mass)*log_upper(1-t)


def leaf(node, corners, h, T, H, covers):
    index, y, z, rows = node
    require(type(index) is int and 0 <= index < len(PROFILES))
    m, *pars = PROFILES[index]
    a, b, g, C, lower, upper = [Q(v, 10**7) for v in pars]
    q = h-m
    require(q >= 0 and type(rows) is list and len(rows) == m)
    require(m == 1 or b or (T == q == 0))
    vert = {v[:m] for v in corners}
    require(all(min(v)>lower for v in vert))
    R, U = H, T
    W = []
    for row in rows:
        require(type(row) is list and len(row) == 5)
        J, price, L, K, D = map(number, row)
        require(0 < J <= upper and price > 0 and L > 0)
        require(covers(row[2],row[4]))
        if T:
            require(exp(L-price)+exp(L-K) < 1)
        else:
            require(price == L and K == 0)
        R += J*(H-price-D)
        U += J*(T-K)
        W.append((J,price))
    require(R > 0 and (not T or U > 0))
    mu = q*exp(-R/q).hi if q else Q(0)
    if T:
        mu += exp(-U).hi
    y, z = number(y), number(z)
    if m == 1:
        require(0 < y < 1 and 0 < z < 1 and mu > 0)
        p, (J, price) = min(vert)[0], W[0]
        require(J*(price-log_upper(1/p)) > log_upper(1/(1-y)) + y/z-y)
        require(log_upper(mu/y)+J*fee(p,z) < (1-y)*(1-z))
        return
    require(y == z == 0)
    for v in vert:
        total = g*mu*exp(sum(J*fee(p,b) for p,(J,_) in zip(v,W))).hi if b else 0
        fees = [J*fee(p,a) for p,(J,_) in zip(v,W)]
        for i,(J,price) in enumerate(W):
            other = sum(fees[:i]+fees[i+1:])
            total += exp(J*(log_upper(1/v[i])-price)+other).hi
        require(total < C)


def check(data, retained, boot):
    require(type(data) is list)
    earlier = {h: [] for h in range(1,5)}
    targets = {3:295390000,4:521933900,5:785200000}
    @lru_cache(None)
    def queries(h, prior):
        return pages(retained[h-2], prior, boot if h==2 else None)
    for stage in data:
        require(type(stage) is list and len(stage)==7 and type(stage[0]) is int)
        h, t, height, scale, tree, slope, out = stage
        T, H, s, S, A = map(number, (t,height,scale,slope,out))
        require(min(H,s,A)>0 and S>=T)
        if T:
            require(2<=h<=4 and exp(-S).hi+s<=1)
        else:
            require(0 < height == targets.pop(h,0) and s==1 and S==0)
        if S == T:
            require(A == H)
        else:
            require(any(x>slope and (out-y)*(slope-t)>=(height-out)*(x-slope)
                        for x,y in earlier[h]))
        supports = queries(h,tuple(earlier[h-1]))
        P = tuple((s/i,)*i+(Q(0),)*(h-i) for i in range(1,h+1))
        todo = [(P,tree)]
        while todo:
            P, node = todo.pop()
            require(type(node) is list and len(node) in (4,5))
            if len(node)==4:
                leaf(node,P,h,T,H,supports)
                continue
            i,j,u,left,right = node
            require(type(i) is type(j) is int and 0<=i<j<h)
            f = number(u)
            require(0<f<1)
            mid = tuple(x+f*(y-x) for x,y in zip(P[i],P[j]))
            todo.append((P[:j]+(mid,)+P[j+1:],left))
            todo.append((P[:i]+(mid,)+P[i+1:],right))
        if S:
            earlier[h].append((slope,out))
    require(not targets)
    for d,r,b in [(2953900,2953910,"19.19"),(5219339,5219340,"184.82"),(7852000,7852010,"2571")]:
        require(d<r and log(Q(b)).lo>Q(r,1000000))
    return True
