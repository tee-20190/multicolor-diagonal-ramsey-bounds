"""Verify affine bounds using one and two columns."""
from elementary import F, require, unpack, ex, ln, K, B, weight

def first(a,H,M,v,y,z):
    p = 1-ex(-a)-ex(-M)
    A = -ln(v,False)
    require(0 < v < 1 and 0 < p < 1 and min(a,H,M)>0 and A>H)
    J = H/(A-H)
    require(J>weight(p,A,y,z))
    require(-B(p,y,z,J)+J*ln(1-v,False) > (1+J)*ln(1-p))

def upper(row,p,T,D):
    a,H,M,v,y,z,w,t = unpack(row,8)
    first(a,H,M,v,y,z)
    J = weight(p,a,w,t)
    b = D+J*(D-a-H)
    c = T+J*(T-M)
    require(ex(-b)+ex(-c)<ex(-B(p,w,t,J),False))

def pair(row,p,T,D,left,right):
    x = unpack(row,14)
    a,H,M,J,v,y,z,b,I,N,L,s,w,u = x
    first(a,H,M,v,y,z)
    first(b,I,N,s,w,u)
    require(0 < min(J,L) and max(J,L)<=F(11,5))
    require(J*(a+H)+L*(b+I) < (1+J+L)*D)
    cost = T+J*(T-M)+L*(T-N)
    require(cost>0)
    th,t,h = F(32135,100000), F(53349,100000), F(90873,100000)
    for d in (left,right):
        P,Q = p+d,p-d
        require(F(27,100)<Q<=P<1)
        fee = ex(-J*(a+ln(P,False))+L*K(Q,th))
        fee += ex(-L*(b+ln(Q,False))+J*K(P,th))
        fee += h*ex(-cost+J*K(P,t)+L*K(Q,t))
        require(fee<F(85090,100000))

def check(data):
    cuts = [F(i,1000) for i in (0,14,32,56,84,110)]
    require(type(data) is list and len(data)==24)
    for i,entry in enumerate(data):
        require(type(entry) is list and len(entry)==4)
        T,D = unpack(entry[:2],2)
        rows,high = entry[2:]
        require(T==F(30+i,20) and D>0 and type(rows) is list and len(rows)==5)
        p = (1-ex(-T))/2
        upper(high,p+cuts[-1],T,D)
        for j,row in enumerate(rows):
            pair(row,p,T,D,cuts[j],cuts[j+1])
    return True
