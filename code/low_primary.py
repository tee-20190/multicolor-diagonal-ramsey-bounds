"""Homogeneous expansion in simplex coordinates followed by dyadic power-series bounds."""
from low_translate import children
from itertools import permutations, product
from math import factorial, prod, comb
from fractions import Fraction as F
from collections import defaultdict, Counter
from functools import lru_cache

S = 10**26
D = 1 << 150
N = 1024
E = [(i,d-i) for d in range(10) for i in range(d+1)]

def require(cond):
    if not cond:
        raise ValueError("Schur polynomial certificate failed")

def polynomial(data,n,C):
    require(type(data) is dict and 0 < len(data) <= 120)
    groups = {}
    a = n-2
    z0 = (0,)*(n-1)
    mult = [z0]+[tuple(a*(n-1)//r if i<=r else 0 for r in range(n-1,0,-1))
                 for i in range(1,n)]+[z0]
    for tag,v in data.items():
        require(type(tag) is str and len(tag)==n and set(tag)<=set("0123456789"))
        idx = list(map(int,tag))
        require(idx==sorted(idx,reverse=True) and 1<=sum(idx)<=9)
        require(type(v) is int and 0<v<=2*S)
        for seq,count in Counter(permutations(idx)).items():
            key = tuple(i for i,j in enumerate(seq) for _ in range(j))+(n,)*(9-sum(idx))
            groups[key] = {(z0,0,0):v*count}
    for _ in range(9):
        new = defaultdict(lambda:defaultdict(int))
        for key,terms in groups.items():
            upd,z = new[key[:-1]],key[-1]
            for (p,i,j),b in terms.items():
                for r,h in enumerate(mult[z]):
                    u = p[:r]+(p[r]+1,)+p[r+1:]
                    if h!=a: upd[u,i+(z!=n),j] += b*(a-h)
                    if h: upd[u,i,j+1] += b*h
        groups = new
    out = groups[()]
    require(sum(data.values()) <= 3*S)
    for p in product(range(10),repeat=n-1):
        if sum(p)!=9: continue
        f = S*factorial(n)*a**9*factorial(9)//prod(map(factorial,p))
        yield [out[p,i,j]*N**(i+j) if i+j else f*C//10000 for i,j in E],f

@lru_cache(50000)
def floor_exp(num, den):
    x = D+(num*D)//(den<<45)
    require(x>=0)
    for _ in range(45):
        x = x*x//D
    return x

def tails_and_costs(n,neg,pos,A,B):
    require(floor_exp(-neg*N,100)>4*((2*n-3)*N)**9*D*10**9)
    p,J,cap,top,budget,logs = ((F(4,25),6,F(19,2),14000,20,[(-599,18),(129,-69)]) if n==4
                      else (F(37,250),6,10,23000,20,[(-384,16),(125,-56)]))
    costs = []
    for t,(a,b) in zip([F(neg,100),F(pos,100)],logs):
        x,y = 1-t+t/p,1-t
        require(min(x,y)>0 and x*D<=floor_exp(a,100) and y*D<=floor_exp(b,100))
        costs.append(J*(p*x*a+(1-p)*y*b)/100)
    require(costs[0]<=F(6,5) and costs[0]+(n-1)*costs[1]<=cap)
    require(floor_exp(-cap.numerator,cap.denominator)*top>D and floor_exp(-6,5)*4>D)
    require(n*(4*A+top*B) < budget*10**5)

def validate():
    for a,b in E:
        row = [int((i,j)==(a,b)) for i,j in E]
        got = list(children(row))
        require([(r,s) for r,s,v in got]==list(product((-1,1),repeat=2)))
        for r,s,v in got:
            require(v==[comb(a,i)*comb(b,j)*(1<<(9-a-b))*r**(a-i)*s**(b-j)
                        if a>=i and b>=j else 0 for i,j in E])

def boxes(row,A,tests,x=0,y=0,d=1):
    if x-y>=2*N: return
    scale = D*10**9*100*d
    f = A*d**9
    for test in tests:
        u=v=w=0
        for a,b,c in test:
            rad=(abs(a)+abs(b))*N
            if rad>100*d:
                u+=floor_exp(a*x+b*y-rad,100*d)*c
                continue
            e = floor_exp(a*x+b*y,100*d)*c
            u+=e
            v+=e*a
            w+=e*b
        slack = u*100*d*f-row[0]*scale
        if slack < abs(row[1]*scale-w*N*f)+abs(row[2]*scale-v*N*f)+sum(map(abs,row[3:]))*scale:
            break
    else:return
    require(d<2**24)
    for r,s,nxt in children(row):
        if 2*(x-y)+N*(r-s)>=2*N: continue
        boxes(nxt,A,tests,2*x+N*r,2*y+N*s,d*2)

def certify(data,n):
    if n==4:
        C,neg,pos,A,B,prices = 3470,-19,50,10000,20,[(100,54,10**9),(27,81,39*10**7)]
    else:
        C,neg,pos,A,B,prices = 2140,-17,43,45000,8,[(100,68,10**9)]
    tails_and_costs(n,neg,pos,A,B)
    tests = [[item,(neg,0,A),(neg,(n-1)*pos,B)] for item in prices]
    validate()
    for row,f in polynomial(data,n,C):
        boxes(row,f,tests)
    return True
