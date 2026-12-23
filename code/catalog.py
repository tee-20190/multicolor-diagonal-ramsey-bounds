"""Convex interpolation of certified supporting lines."""
from bisect import bisect_left
from functools import lru_cache
from elementary import F, require
from boot import profile


def retained_nodes(rows):
    a,s = rows[0]
    y = 180*a+9*s
    out = [(0,180*a),(9,y)]
    for j,row in enumerate(rows[1:],10):
        y += row[0]
        out.append((j,y))
    return out


def catalog(stage, boot, earlier):
    nodes = retained_nodes(stage)
    extra = []
    if boot:
        knots,_ = profile(boot)
        for x,y in knots:
            if x>4:
                u,v = extra[-1]
                if u<4:
                    extra.append((F(4),v+(y-v)*(4-u)/(x-u)))
                break
            extra.append((x,y))

    def initial(x):
        den = 10**15
        t = x.numerator*den
        d = x.denominator
        ans = F(max(y*d-j*t for j,y in nodes),180*d*den)
        if extra:
            ans = min(ans,max(y-x*j for j,y in extra))
        return ans

    points = list(earlier)
    for j in range(1,240):
        x = F(j,50)
        points.append((x,initial(x)))
    hull = []
    for x,y in sorted(points):
        if hull and x==hull[-1][0]:
            continue
        while len(hull)>1:
            (u,v),(a,b) = hull[-2:]
            if (b-v)*(x-a)<(y-b)*(a-u):
                break
            hull.pop()
        hull.append((x,y))
    xs = [x for x,y in hull]

    @lru_cache(None)
    def allowed(L,D):
        i = bisect_left(xs,L)
        if i<len(xs):
            x,y = hull[i]
            if L==x and D>=y:
                return True
            if i>0:
                a,b = hull[i-1]
                if (D-b)*(x-a)>=(y-b)*(L-a):
                    return True
        return D>=initial(L)
    return allowed
