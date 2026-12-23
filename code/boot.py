"""One-column induction using a piecewise linear bound for its own pages."""
from elementary import F, require, ex, ln, B


def profile(data):
    require(type(data) is list and len(data)==3)
    a, s, rows = data
    require(type(rows) is list and type(a) is type(s) is int)
    scale = 10**10
    a, s = F(a,scale), F(s,scale)
    require(min(a,s)>0 and ex(-a)+ex(-s)<1)
    t = F(1,50)
    sites = [(F(0),a), (t,a+s*t)]
    decoded = []
    for row in rows:
        require(type(row) is list and len(row)==7)
        require(all(type(x) is int and x>0 for x in row))
        decoded.append(tuple(F(x,scale) for x in row))
        u, slope = decoded[-1][:2]
        require(t<u<=10)
        sites.append((u,sites[-1][1]+slope*(u-t)))
        t = u
    require(t==10)
    return sites,decoded


def check(data):
    sites, decoded = profile(data)
    tangent = ln(F(11,10))
    for i, (_,s,J,a,k,y,z) in enumerate(decoded,1):
        if ex(-a)+ex(-k)>=1:
            require(k>tangent and a+10*k>ln(11)+10*tangent)
            require(all(a+k*t>=f for t,f in sites))
        p = 1-ex(-s)
        require(0<y<1 and 0<z<1 and 0<p<1)
        require(J*(a+ln(p,False))>-ln(1-y,False)+y*(1-z)/z)
        b = B(p,y,z,J)
        for t,f in sites[i:i+2]:
            require((1+J)*f > J*(a+k*t)+b*t)
    return True
