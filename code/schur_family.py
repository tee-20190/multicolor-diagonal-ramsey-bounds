"""Homogeneous expansion in simplex coordinates followed by dyadic power-series bounds."""
from itertools import permutations, product
from math import factorial, prod, comb
from fractions import Fraction as F
from collections import defaultdict, Counter
from functools import lru_cache

S = 10**19
D = 1 << 150
N = 512
E = [(i,d-i) for d in range(8) for i in range(d+1)]

def require(cond):
    if not cond:
        raise ValueError("Schur polynomial certificate failed")

def polynomial(data,n,C):
    require(type(data) is dict and 0 < len(data) <= 50)
    out = defaultdict(int)
    a = n-2
    z0 = (0,)*(n-1)
    mult = [z0]+[tuple(a*(n-1)//r if i<=r else 0 for r in range(n-1,0,-1))
                 for i in range(1,n)]+[z0]
    for tag,v in data.items():
        require(type(tag) is str and len(tag)==n and set(tag)<=set("01234567"))
        idx = list(map(int,tag))
        require(idx==sorted(idx,reverse=True) and 1<=sum(idx)<=7)
        require(type(v) is int and 0<v<=2*S)
        for seq,count in Counter(permutations(idx)).items():
            terms = {(z0,0,0):v*count}
            for z in [i for i,j in enumerate(seq) for _ in range(j)]+[n]*(7-sum(idx)):
                upd = defaultdict(int)
                for (p,i,j),b in terms.items():
                    for r,h in enumerate(mult[z]):
                        u = p[:r]+(p[r]+1,)+p[r+1:]
                        if h!=a: upd[u,i+(z!=n),j] += b*(a-h)
                        if h: upd[u,i,j+1] += b*h
                terms = upd
            for k,b in terms.items(): out[k]+=b
    require(sum(data.values()) <= 3*S)
    for p in product(range(8),repeat=n-1):
        if sum(p)!=7: continue
        f = S*factorial(n)*a**7*factorial(7)//prod(map(factorial,p))
        yield [out[p,i,j]*N**(i+j) if i+j else f*C//10000 for i,j in E],f

@lru_cache(50000)
def floor_exp(num, den):
    x = D+(num*D)//(den<<45)
    require(x>=0)
    for _ in range(45):
        x = x*x//D
    return x

def tails_and_costs(n,neg,pos,A,B):
    require(floor_exp(-neg*N,100)>4*((2*n-3)*N)**7*D*10**9)
    p,J,cap,top,budget,logs = ((F(4,25),5,F(19,2),14000,13,[(-599,18),(138,-82)]) if n==4
                      else (F(37,250),F(11,2),11,60000,8,[(-384,16),(133,-65)]))
    costs = []
    for t,(a,b) in zip([F(neg,100),F(pos,100)],logs):
        x,y = 1-t+t/p,1-t
        require(min(x,y)>0 and x*D<=floor_exp(a,100) and y*D<=floor_exp(b,100))
        costs.append(J*(p*x*a+(1-p)*y*b)/100)
    require(costs[0]<=1 and costs[0]+(n-1)*costs[1]<=cap)
    require(floor_exp(-cap.numerator,cap.denominator)*top>D and floor_exp(-1,1)*3>D)
    require(n*(3*A+top*B) < budget*10**5)

def transform(r,s):
    return [[(k,comb(a,i)*comb(b,j)*(1<<(7-a-b))*r**(a-i)*s**(b-j))
             for k,(a,b) in enumerate(E) if a>=i and b>=j] for i,j in E]

def boxes(row,A,trans,tests,x=0,y=0,d=1):
    if x-y>=2*N: return
    scale = D*10**9*100*d
    f = A*d**7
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
    for r,s,t in trans:
        if 2*(x-y)+N*(r-s)>=2*N: continue
        nxt = [sum(row[k]*coef for k,coef in a) for a in t]
        boxes(nxt,A,trans,tests,2*x+N*r,2*y+N*s,d*2)

def certify(data,n):
    if n==4:
        C,neg,pos,A,B,prices = 4673,-19,56,10000,20,[(100,69,10**9),(32,96,54*10**7)]
    else:
        C,neg,pos,A,B,prices = 3188,-17,48,10000,2,[(100,88,10**9)]
    tails_and_costs(n,neg,pos,A,B)
    tests = [[item,(neg,0,A),(neg,(n-1)*pos,B)] for item in prices]
    trans = [(r,s,transform(r,s)) for r in (-1,1) for s in (-1,1)]
    for row,f in polynomial(data,n,C):
        boxes(row,f,trans,tests)
    return True
