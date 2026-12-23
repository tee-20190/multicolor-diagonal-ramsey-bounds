"""Independent extraction by cardinal interpolation on simplex and rectangular grids."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, lcm, prod

def gate(ok):
    if not ok:
        raise ValueError("independent polynomial recount failed")

def basis(nodes):
    cols = []
    for i in nodes:
        b = [Q(1)]
        for j in nodes:
            if i == j: continue
            b = [(a*(-512-j)+c*(512-j))/(i-j) for a,c in zip(b+[0],[0]+b)]
        cols.append([x/comb(7,k) for k,x in enumerate(b)])
    den = lcm(*(x.denominator for row in cols for x in row))
    return [[int(x*den) for x in row] for row in zip(*cols)], den

def simplex(alpha,indices):
    terms = {(0,)*len(alpha):1}
    for j,t in enumerate(alpha):
        for l in range(t):
            new = {}
            for i in range(len(alpha)):
                c = 7*(i==j)-l
                for idx,val in terms.items():
                    u = list(idx)
                    u[i] += 1
                    key = tuple(u)
                    new[key] = new.get(key,0)+c*val
            terms = new
    d = factorial(7)//prod(map(factorial,alpha))
    return [terms[k]*d*prod(map(factorial,k)) for k in indices]

def samples(data,n,grid,points):
    allowed = {''.join(map(str,reversed(t))) for t in combinations_with_replacement(range(8),n)
               if 1<=sum(t)<=7}
    gate(type(data) is dict and data and set(data)<=allowed)
    gate(all(type(v) is int and 1<=v<=2*10**19 for v in data.values()))
    gate(sum(data.values())<=3*10**19)
    L = lcm(*range(1,n))
    G = 7*L
    scale = G**7*factorial(n)*10**19
    offset = (4673 if n==4 else 3188)*scale//10000
    terms = {}
    for tag,v in data.items():
        for powers in permutations(map(int,tag)):
            terms[powers] = terms.get(powers,0)+v*G**(7-sum(powers))
    coeff = [(w,)+key+(0,)*(5-n) for key,w in terms.items()]
    vals = []
    for alpha in points:
        factors = [0]+[sum(alpha[j-1]*(n-1)*(L//j) for j in range(i,n)) for i in range(1,n)]
        row = []
        for x,t in product(grid,repeat=2):
            values = [G*x+z*(t-x) for z in factors]+[1]*(5-n)
            a,b,c,d,e = [[v**i for i in range(8)] for v in values]
            row.append(offset+sum(w*a[i]*b[j]*c[k]*d[l]*e[h] for w,i,j,k,l,h in coeff))
        vals.append(row)
    return vals,scale

def nets(data,n):
    points = [p for p in product(range(8),repeat=n-1) if sum(p)==7]
    grid = range(-448,449,128)
    b,den = basis(grid)
    vals,scale = samples(data,n,grid,points)
    weights = [simplex(a,points) for a in points]
    def dot(u,v): return sum(x*y for x,y in zip(u,v))
    for w in zip(*weights):
        h = [dot(w,v) for v in zip(*vals)]
        u = [[dot(k,h[i:i+8]) for k in b] for i in range(0,64,8)]
        v = [[dot(k,col) for col in zip(*u)] for k in b]
        yield v,scale*den**2*factorial(7)**2
