"""Cover all normalized sorted degree triples by finite convex cells."""
from elementary import F, require, unpack, ex, ln, K, B, weight

D = F(298054,100000)
U,V = F(4409,10000), F(243,1000)
TH,CAP = F(31,100), F(730,1000)
GAMMA,BASE = F(29806,10000), F(197,10)

def support(index,rows):
    require(type(index) is int and 30<=index<54)
    return unpack(rows[index-30][:2],2)

def leaf(P,data,rows):
    m = len(P)
    require(len(data)==2*m)
    J = unpack(data[m:],m)
    require(0<min(J) and max(J)<=F(17,5))
    lines = [support(i,rows) for i in data[:m]]
    u = D-sum(j*(T+H-D) for j,(T,H) in zip(J,lines))
    require(u>0)
    th,cap = (TH,CAP) if m==3 else (F(19884,100000),F(68812,100000))
    for v in P:
        require(min(v)>(F(6,25) if m==3 else F(1,4)))
        amounts = [j*K(p,th) for j,p in zip(J,v)]
        price = sum(ex(sum(amounts)-amounts[i]-J[i]*(lines[i][0]+ln(v[i],False)))
                    for i in range(m))
        if m==2:
            price += F(760652,10**6)*ex(sum(j*K(p,F(386825,10**6))
                                        for j,p in zip(J,v))-u)
        require(price<cap)

def visit(P,data,rows,level=0):
    require(type(data) is list and level<20)
    if len(data)!=3:
        leaf(P,data,rows)
        return
    i,left,right = data
    require(type(i) is int and 0<=i<len(P))
    x,y,*rest = P[i:]+P[:i]
    mid = [(a+b)/2 for a,b in zip(x,y)]
    visit([x,mid]+rest,left,rows,level+1)
    visit([mid,y]+rest,right,rows,level+1)

def check(data,rows):
    require(type(data) is list and len(data)==6)
    T,H = support(data[0],rows)
    y,z = unpack(data[1:3],2)
    J = weight(U,T,y,z)
    require(J*(T+H)+2*(ln(2)+B(U,y,z,J)) < (1+J)*D)
    s = (1-V)/2
    require(0<V<F(1,3)<s<U<1-2*V)
    p,q = [F(1,3)]*3,[U,(1-U)/2,(1-U)/2]
    r,w = [U,1-U-V,V],[s,s,V]
    visit([w[:2],r[:2]],data[3],rows)
    visit([p,q,r],data[4],rows)
    visit([p,r,w],data[5],rows)
    require(D<GAMMA and ex(GAMMA)<BASE<20)
    return True
