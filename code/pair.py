"""One-dimensional strip proof using tangent lines and curvature."""
from elementary import F, ex, require, unpack

def profile(row,index):
    a,t,h,A,B,b,C = unpack(row,7)
    require((row[:3],row[6])==[([16000000,32000000,69000000],59250000),
                              ([24000000,44000000,82000000],75700000)][index])
    C += F(1,10**5)
    require(0<A<1 and F(1,7)<B<F(2,5) and F(7,100)<b<F(23,200))
    require(a-b>=F(2,25) and t>=a and h>F(2,3) and C<1)
    require(ex(F(224,25),False)>1+128+F(2,5)*4096)
    require(ex(F(54,5),False)**2>10**6*1900)
    require(F(1,7)*(1+8*b)**16>=2 and F(29,25)**9<10)
    q,d = (1+a)/2,1-a

    def L(s):
        return B*(1+b*s/16)**16

    def verify(l,r,depth):
        require(depth<=24)
        m = (l+r)/2
        # Find a supporting exponential at approximately the worst deviation.
        lo,hi = F(-60),F(60)
        ratio = d*d/(2*L(m))
        for i in range(16):
            u = (lo+hi)/2
            if u+ratio*ex(u/4,False)**4 < q*m:
                lo = u
            else:
                hi = u
        u = (lo+hi)/2
        e = (ex(u/4,False)**4,ex(u/4)**4)
        g = (h*ex(t*m/4,False)**4,h*ex(t*m/4)**4)
        err = max(0,-l)*b*B*(1+b*r/16)**15*(r-l)**2/8
        for s in (l,r):
            z = C+A*s+L(s)*s*s/4+err
            active = min(c*(1+q*s-u)-c*c*d*d/(4*L(s)) for c in e)
            passive = min(c*(1+t*(s-m)) for c in g)
            if min(active,passive)<z:
                verify(l,m,depth+1)
                verify(m,r,depth+1)
                break
    verify(F(-135),F(128),0)

def check(data):
    require(type(data) is list and len(data)==2)
    for index,row in enumerate(data):
        profile(row,index)
    return True
