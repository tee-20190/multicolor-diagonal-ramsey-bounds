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
            b = [(a*(-1024-j)+c*(1024-j))/(i-j) for a,c in zip(b+[0],[0]+b)]
        cols.append([x/comb(9,k) for k,x in enumerate(b)])
    den = lcm(*(x.denominator for row in cols for x in row))
    return [[int(x*den) for x in row] for row in zip(*cols)], den

def simplex(alpha,indices):
    terms = {(0,)*len(alpha):1}
    for j,t in enumerate(alpha):
        for l in range(t):
            new = {}
            for i in range(len(alpha)):
                c = 9*(i==j)-l
                for idx,val in terms.items():
                    u = list(idx)
                    u[i] += 1
                    key = tuple(u)
                    new[key] = new.get(key,0)+c*val
            terms = new
    d = factorial(9)//prod(map(factorial,alpha))
    return [terms[k]*d*prod(map(factorial,k)) for k in indices]

def samples(data,n,grid,points):
    allowed = {''.join(map(str,reversed(t))) for t in combinations_with_replacement(range(10),n)
               if 1<=sum(t)<=9}
    gate(type(data) is dict and data and set(data)<=allowed)
    gate(all(type(v) is int and 1<=v<=2*10**26 for v in data.values()))
    gate(sum(data.values())<=3*10**26)
    L = lcm(*range(1,n))
    G = 9*L
    scale = G**9*factorial(n)*10**26
    offset = (3470 if n==4 else 2140)*scale//10000
    terms = {}
    for tag,v in data.items():
        for powers in permutations(map(int,tag)):
            terms[powers] = terms.get(powers,0)+v*G**(9-sum(powers))
    coeff = [(w,)+key+(0,)*(5-n) for key,w in terms.items()]
    vals = []
    for alpha in points:
        factors = [0]+[sum(alpha[j-1]*(n-1)*(L//j) for j in range(i,n)) for i in range(1,n)]
        row = []
        for x,t in product(grid,repeat=2):
            values = [G*x+z*(t-x) for z in factors]+[1]*(5-n)
            a,b,c,d,e = [[v**i for i in range(10)] for v in values]
            row.append(offset+sum(w*a[i]*b[j]*c[k]*d[l]*e[h] for w,i,j,k,l,h in coeff))
        vals.append(row)
    return vals,scale

def nets(data,n):
    points = [p for p in product(range(10),repeat=n-1) if sum(p)==9]
    grid = range(-576,577,128)
    b,den = basis(grid)
    vals,scale = samples(data,n,grid,points)
    weights = [simplex(a,points) for a in points]
    def dot(u,v): return sum(x*y for x,y in zip(u,v))
    for w in zip(*weights):
        h = [dot(w,v) for v in zip(*vals)]
        u = [[dot(k,h[i:i+10]) for k in b] for i in range(0,100,10)]
        v = [[dot(k,col) for col in zip(*u)] for k in b]
        yield v,scale*den**2*factorial(9)**2
