"""Independent tensor interpolation and Bernstein bisection."""
from fractions import Fraction as Q
from itertools import permutations
from math import comb, factorial, lcm, prod

def gate(ok):
    if not ok:
        raise ValueError("independent three-variable recount failed")

def basis(nodes, lo, hi):
    cols = []
    for i in nodes:
        b = [Q(1)]
        for j in nodes:
            if i == j: continue
            b = [(a*(lo-j)+c*(hi-j))/(i-j) for a,c in zip(b+[0],[0]+b)]
        cols.append([x/comb(len(nodes)-1,k) for k,x in enumerate(b)])
    return list(zip(*cols))

def nets(data,C):
    allowed = {str(i)+str(j)+str(k) for i in range(1,8) for j in range(i+1)
               for k in range(j+1) if i+j+k<=7}
    gate(type(data) is dict and data and set(data)<=allowed)
    gate(all(type(v) is int and 1<=v<=2*10**16 for v in data.values()))
    gate(sum(data.values())<=3*10**16)
    terms = [(i,j,k,v) for tag,v in data.items() for i,j,k in permutations(map(int,tag))]
    def value(x,t,r):
        y,z = t-r*(t-x), t+r*(t-x)
        return Q(C,10000)+Q(sum(x**i*y**j*z**k*v for i,j,k,v in terms),6*10**16)
    grid = range(-224,225,64)
    basis_q = basis([0,1,4,9],0,Q(1,2))+basis([0,1,4,9],Q(1,2),1)
    b = basis(grid,-512,512)
    def dot(a,v): return sum(x*y for x,y in zip(a,v))
    vals = [[[value(x,t,r) for r in range(4)] for t in grid] for x in grid]
    for weights in basis_q:
        h = [[dot(weights,v) for v in row] for row in vals]
        u = [[dot(k,row) for k in b] for row in h]
        v = [[dot(k,col) for col in zip(*u)] for k in b]
        scale = lcm(*(x.denominator for row in v for x in row))
        yield [[int(x*scale) for x in row] for row in v],scale

def bisect(net):
    lo,hi = [],[]
    for c in zip(*net):
        a,b = [],[]
        while c:
            a.append(c[0]<<(len(c)-1))
            b.append(c[-1]<<(len(c)-1))
            c = [x+y for x,y in zip(c,c[1:])]
        lo.append(a)
        hi.append(b[::-1])
    return (lo,hi)

B = 10**36
from functools import lru_cache
@lru_cache(40000)
def lower(a,d):
    d *= 4096
    n = sum((factorial(9)//factorial(j))*a**j*d**(9-j) for j in range(10))
    z = max(0,n*B//(factorial(9)*d**9))
    for _ in range(12): z = z*z//B
    return z

def visit(net,den,test,x=0,y=0,d=1):
    if x>=y+1024: return
    c=g=h=0
    for i,j,wt in [test,(-16,0,500),(-16,138,1)]:
        a = i*x+j*y
        rad = 512*(abs(i)+abs(j))
        if rad>=100*d:
            c += wt*lower(a-rad,100*d)
        else:
            w = wt*lower(a,100*d)
            c += w
            g += i*w
            h += j*w
    factor = 700*d*B*10000000
    if all(t*factor<=den*(700*d*c+512*((2*i-7)*g+(2*j-7)*h))
           for i,row in enumerate(net) for j,t in enumerate(row)):
        return
    gate(d<2**25)
    for i,a in enumerate(bisect(net)):
        for j,b in enumerate(bisect(a)):
            visit(b,den<<14,test,2*x+1024*i-512,2*y+1024*j-512,2*d)

def fees():
    def ln(x):
        v = (x-1)/(x+1)
        return 2*sum(v**j/j for j in range(1,65,2))+2*abs(v)**65/(65*(1-v*v))
    def price(t):
        m,n = 1+Q(43,7)*t,1-t
        gate(m>0 and n>0)
        return Q(9,100)*(7*m*ln(m)+43*n*ln(n))
    a,b = price(Q(-4,25)),price(Q(69,100))
    gate(a<=Q(7,10) and a+2*b<=Q(89,10))
    gate(lower(-7,10)*21>10*B and lower(-89,10)*7400>B and 3*(500*21+74000)<260000)
    gate(lower(2048,25)>10000000*4*1536**7*B)

def check(data):
    fees()
    gate(isinstance(data,list) and len(data)==2)
    for entry,p in zip(data,[(20,34,604,5370),(24,38,710,6200)]):
        gate(type(entry) is list and len(entry)==5 and tuple(entry[:4])==p)
        gate(all(type(t)==int for t in entry[:4]))
        a,t,h,c = p
        for net,den in nets(entry[-1], c+26):
            for test in ((100,2*a,10000000),(t,t+t,10000*h)):
                visit(net,den,test)
    return True
