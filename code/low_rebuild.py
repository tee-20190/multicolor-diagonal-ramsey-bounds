"""Independent bisection of tensor Bernstein nets with affine exponential bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from low_interpolate import gate, nets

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
    if x>=y+2048: return
    for test in tests:
        c=g=h=0
        for i,j,wt in test:
            a = i*x+j*y
            rad = 1024*(abs(i)+abs(j))
            if rad>=100*d:
                c += wt*lower(a-rad,100*d)
            else:
                w = wt*lower(a,100*d)
                c += w
                g += i*w
                h += j*w
        factor = 900*d*B*10**9
        base = den*(900*d*c-9216*(g+h))
        dy = 2048*h*den
        dx = 2048*g*den
        if any(t*factor>base+i*dx+j*dy for i,row in enumerate(net) for j,t in enumerate(row)):
            break
    else: return
    gate(d<2**25)
    for i,a in enumerate(bisect(net)):
        for j,b in enumerate(bisect(a)):
            visit(b,den<<18,tests,2*x+2048*i-1024,2*y+2048*j-1024,2*d)

def fees(n):
    def ln(x):
        v = (x-1)/(x+1)
        return 2*sum(v**j/j for j in range(1,65,2))+2*abs(v)**65/(65*(1-v*v))
    if n==4:
        p,J,b,q = Q(16,100),6,Q(19,100),Q(50,100)
        cap,limit = Q(19,2),14000
        gate(4*(10000*4+20*limit)<2000000)
    else:
        p,J,b,q = Q(148,1000),6,Q(17,100),Q(43,100)
        cap,limit = Q(10),23000
        gate(5*(45000*4+8*limit)<2000000)
    gate(b<p/(1-p) and J*b<Q(6,5))
    x,y = 1+(1-p)*q/p,1-q
    gate(J*(b+(n-1)*(p*x*ln(x)+(1-p)*y*ln(y))) < cap)
    gate(lower(-6,5)*4>B and lower(-cap.numerator,cap.denominator)*limit>B)
    gate(lower(1024*b.numerator,b.denominator)>10**9*4*((2*n-3)*1024)**9*B)

def recount(data,n):
    fees(n)
    if n==4:
        buf = [(-19,0,10000),(-19,150,20)]
        tests = [buf+[(100,54,10**9)],buf+[(27,81,390000000)]]
    else:
        tests = [[(100,68,10**9),(-17,0,45000),(-17,172,8)]]
    for net,den in nets(data,n):
        visit(net,den,tests)
    return True
