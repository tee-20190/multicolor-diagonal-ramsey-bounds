"""Independent bisection of tensor Bernstein nets with affine exponential bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from schur_interpolate import gate, nets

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
    return lo,hi

B = 10**36
@lru_cache(50000)
def lower(a,d):
    d *= 4096
    n = sum((factorial(9)//factorial(j))*a**j*d**(9-j) for j in range(10))
    z = max(0,n*B//(factorial(9)*d**9))
    for _ in range(12): z = z*z//B
    return z

def visit(net,den,tests,x=0,y=0,d=1):
    if x>=y+1024: return
    for test in tests:
        c=g=h=0
        for i,j,wt in test:
            a = i*x+j*y
            rad = 512*(abs(i)+abs(j))
            if rad>=100*d:
                c += wt*lower(a-rad,100*d)
            else:
                w = wt*lower(a,100*d)
                c += w
                g += i*w
                h += j*w
        factor = 700*d*B*10**9
        base = den*(700*d*c-3584*(g+h))
        dy = 1024*h*den
        dx = 1024*g*den
        if any(t*factor>base+i*dx+j*dy for i,row in enumerate(net) for j,t in enumerate(row)):
            break
    else: return
    gate(d<2**25)
    for i,a in enumerate(bisect(net)):
        for j,b in enumerate(bisect(a)):
            visit(b,den<<14,tests,2*x+1024*i-512,2*y+1024*j-512,2*d)

def fees(n):
    def ln(x):
        v = (x-1)/(x+1)
        return 2*sum(v**j/j for j in range(1,65,2))+2*abs(v)**65/(65*(1-v*v))
    if n==4:
        p,J,b,q = Q(16,100),5,Q(19,100),Q(56,100)
        cap,limit = Q(19,2),14000
        gate(4*(10000*3+20*limit)<1300000)
    else:
        p,J,b,q = Q(148,1000),Q(11,2),Q(17,100),Q(48,100)
        cap,limit = Q(11),60000
        gate(5*(10000*3+2*limit)<800000)
    gate(b<p/(1-p) and J*b<1)
    x,y = 1+(1-p)*q/p,1-q
    gate(J*(b+(n-1)*(p*x*ln(x)+(1-p)*y*ln(y))) < cap)
    gate(lower(-1,1)*3>B and lower(-cap.numerator,cap.denominator)*limit>B)
    gate(lower(512*b.numerator,b.denominator)>10**9*4*((2*n-3)*512)**7*B)

def recount(data,n):
    fees(n)
    if n==4:
        buf = [(-19,0,10000),(-19,168,20)]
        tests = [buf+[(100,69,10**9)],buf+[(32,96,540000000)]]
    else:
        tests = [[(100,88,10**9),(-17,0,10000),(-17,192,2)]]
    for net,den in nets(data,n):
        visit(net,den,tests)
    return True
