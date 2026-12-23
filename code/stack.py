"""Primary check of the hierarchy. Every scaled scalar is a rational."""
from functools import lru_cache
from elementary import F, ex, ln, B, K, require
from catalog import catalog

RAW = [
    (1,"0","0","0","0",".01","15"),
    (2,".32135",".53349",".90873",".85090",".25","3.4"),
    (2,".19884",".386825",".760652",".68812",".25","3.4"),
    (2,".16",".32",".69",".5925",".14","4.5"),
    (2,".24",".44",".82",".757",".14","4.5"),
    (3,".31","0","0",".73",".24","3.4"),
    (3,".2",".34",".604",".537",".14","4.5"),
    (3,".24",".38",".710",".620",".14","4.5"),
    (4,".23",".32",".54",".466",".16","5"),
    (5,".22","0","0",".318",".148","5.5"),
    (5,".17","0","0",".212",".148","6"),
    (4,".18",".27",".39",".345",".16","6"),
]
MENU = [(m,*map(F,v)) for m,*v in RAW]


def value(x):
    require(type(x) is int and x>=0)
    return F(x,10**8)


def leaf(h,H,T,P,allowed,node):
    i,y,z,rows = node
    require(type(i) is int and 0<=i<len(MENU))
    m,a,b,g,c,p0,j0 = MENU[i]
    require(m<=h and type(rows) is list and len(rows)==m)
    R,U = H,T
    J,X = [],[]
    for row in rows:
        require(type(row) is list and len(row)==5)
        j,x,l,k,d = map(value,row)
        require(0<j<=j0 and min(l,x)>0 and allowed(l,d))
        require(ex(-x)+ex(-k)<ex(-l,False) if T else (x==l and not k))
        R += j*(H-d-x)
        U += j*(T-k)
        J.append(j)
        X.append(x)
    require(R>0 and (not T or U>0))
    q = h-m
    mu = (ex(-U) if T else 0)+(q*ex(-R/q) if q else 0)
    y,z = value(y),value(z)
    require(all(min(v[:m])>p0 for v in P))
    if m==1:
        p = min(v[0] for v in P)
        require(0<y<1 and 0<z<1 and mu>0 and p<1)
        require(J[0]*(X[0]+ln(p,False))>-ln(1-y,False)+y*(1-z)/z)
        require(mu<ex(-B(p,y,z,J[0]),False))
        return
    require(y==z==0 and (not mu or b>0))
    for v in P:
        p = v[:m]
        w = [j*K(t,a) for t,j in zip(p,J)]
        cost = sum(ex(sum(w)-w[k]-J[k]*(X[k]+ln(p[k],False))) for k in range(m))
        if mu:
            cost += mu*g*ex(sum(j*K(t,b) for t,j in zip(p,J)))
        require(cost<c)


def visit(h,H,T,P,allowed,node,depth=0):
    require(type(node) is list and depth<60 and len(node) in (4,5))
    if len(node)==4:
        return leaf(h,H,T,P,allowed,node)
    i,j,f,left,right = node
    require(type(i) is type(j) is int and 0<=i<j<h)
    t = value(f)
    require(0<t<1)
    mid = [(1-t)*x+t*y for x,y in zip(P[i],P[j])]
    for idx,child in ((j,left),(i,right)):
        points = P.copy()
        points[idx] = mid
        visit(h,H,T,points,allowed,child,depth+1)


def check(data,retained,boot):
    require(type(data) is list)
    lines = {i:[] for i in range(1,6)}
    goals = {3:295390000,4:521933900,5:785200000}

    @lru_cache(None)
    def book(h,points):
        return catalog(retained[h-2],boot if h==2 else None,points)

    for row in data:
        require(type(row) is list and len(row)==7)
        h,t,v,f,node,r,w = row
        require(type(h) is int and 2<=h<=5)
        T,H,s,S,A = map(value,(t,v,f,r,w))
        require(H>0 and s>0 and A>0)
        if S:
            require(h<5 and 0<T<=S and s+ex(-S)<=1)
            if T==S:
                require(A==H)
            else:
                require(any(x>S and A*(x-T)>=y*(S-T)+H*(x-S) for x,y in lines[h]))
            lines[h].append((S,A))
        else:
            require(s==1 and T==0 and H==A and v==goals.pop(h,0))
        P = [[s/i]*i+[F(0)]*(h-i) for i in range(1,h+1)]
        visit(h,H,T,P,book(h,tuple(lines[h-1])),node)
    require(not goals)
    for a,g,b in [(2953900,295391,1919),(5219339,521934,18482),(7852000,785201,257100)]:
        require(F(a,10**6)<F(g,10**5))
        require(ex(F(g,10**5))<F(b,100))
    return True
