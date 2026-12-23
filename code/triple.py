"""Tensor polynomial on a box via centered coefficients and affine minorants."""
from itertools import permutations
from math import comb
from fractions import Fraction as F

S = 10**16
A = 18*S*8

D = 1 << 100
from functools import lru_cache
E = [(i,j) for d in range(8) for i in range(d+1) for j in [d-i]]

def require(cond):
    if not cond:
        raise ValueError("three-column polynomial failed")

def polynomial(data,C):
    require(type(data) is dict and 0 < len(data) <= 30)
    out = [{k:0 for k in E} for _ in range(8)]
    for abc,v in data.items():
        require(type(abc) is str and len(abc)==3 and set(abc)<=set("01234567"))
        idx = list(map(int,abc))
        require(idx==sorted(idx,reverse=True) and 1<=sum(idx)<=7)
        require(type(v) is int and 0<v<=2*S)
        for i,j,k in permutations(idx):
            for a in range(j+1):
                for b in range(k+1):
                    if (a+b)%2: continue
                    h = (a+b)//2
                    t = v*comb(j,a)*comb(k,b)*(-1)**b
                    for u in range(a+b+1):
                        p = t*comb(a+b,u)*(-1)**u
                        for r in range(2):
                            for l in range(4):
                                for e in range(min(l,h)+1):
                                    coeff = comb(h,e)*r**(h-e)*3*comb(l,e)//comb(3,e)
                                    out[4*r+l][i+u,j+k-u] += p*coeff*2**(3-h)
    require(sum(data.values()) <= 3*S)
    return [[(row[i,j] if i+j else A*C//10000)*512**(i+j) for i,j in E] for row in out]

@lru_cache(40000)
def floor_exp(num, den):
    x = D+(num*D)//(den<<36)
    require(x>=0)
    for _ in range(36):
        x = x*x//D
    return x

def tails_and_costs():
    require(floor_exp(16*512,100)>4*1536**7*D*10**7)
    p = F(7,50)
    costs = []
    for t, a, b in [(F(-16,100), -400,15),(F(69,100), 166,-117)]:
        x,y = 1-t+t/p,1-t
        require(min(x,y)>=0 and x*D<=floor_exp(a,100) and y*D<=floor_exp(b,100))
        costs.append((p*x*a+(1-p)*y*b)/100)
    require(F(9,2)*costs[0]<=F(7,10) and F(9,2)*(costs[0]+2*costs[1]) <= F(89,10))
    require(floor_exp(-89,10)*7400>D and floor_exp(-7,10)*21>10*D)
    require(3*(50*21+7400) < 26000)

def transform(r,s):
    return [[(k,comb(a,i)*comb(b,j)*(1<<(7-a-b))*r**(a-i)*s**(b-j))
             for k,(a,b) in enumerate(E) if a>=i and b>=j] for i,j in E]

def boxes(row, trans, tests, x=0,y=0,d=1):
    if x-y>=1024: return
    u=v=w=0
    for a,b,c in [(-16,0,500),(-16,138,1),tests]:
        e = floor_exp(a*x+b*y,100*d)*c
        if (abs(a)+abs(b))*512>100*d:
            u+=floor_exp(a*x+b*y-(abs(a)+abs(b))*512,100*d)*c
            continue
        u+=e
        v+=e*a
        w+=e*b
    scale = D*10**7*100*d
    f = A*d**7
    slack = u*100*d*f-row[0]*scale
    if slack >= abs(row[1]*scale-w*512*f)+abs(row[2]*scale-v*512*f)+sum(map(abs,row[3:]))*scale:
        return
    require(d<2**25)
    for r,s,t in trans:
        if 2*(x-y)+512*(r-s)>=1024: continue
        nxt = [sum(row[k]*coef for k,coef in a) for a in t]
        boxes(nxt,trans,tests,2*x+512*r,2*y+512*s,d*2)

def check(data):
    tails_and_costs()
    trans = [(r,s,transform(r,s)) for r in (-1,1) for s in (-1,1)]
    require(type(data) is list and len(data)==2)
    for row, pars in zip(data, [[20,34,604,5370],[24,38,710,6200]]):
        require(type(row) is list and len(row)==5 and row[:4]==pars)
        require(all(type(z) is int for z in row[:4]))
        th,t,h,C=pars
        for net in polynomial(row[4], C+26):
            boxes(net,trans,(100,2*th,10**7))
            boxes(net,trans,(t,2*t,h*10000))
    return True
