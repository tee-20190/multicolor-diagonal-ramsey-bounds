"""One-axis integer shifts for degree-nine polynomials."""
def shift(coeff):
    a,b,c,d,e,f,g,h,i,j = coeff + [0]*(10-len(coeff))
    u0 = a+c+e+g+i
    v0 = b+d+f+h+j
    u1 = b+3*d+5*f+7*h+9*j
    v1 = 2*c+4*e+6*g+8*i
    u2 = c+6*e+15*g+28*i
    v2 = 3*d+10*f+21*h+36*j
    u3 = d+10*f+35*h+84*j
    v3 = 4*e+20*g+56*i
    u4 = e+15*g+70*i
    v4 = 5*f+35*h+126*j
    u5 = f+21*h+126*j
    v5 = 6*g+56*i
    u6 = g+28*i
    v6 = 7*h+84*j
    u7 = h+36*j
    v7 = 8*i
    u8 = i
    v8 = 9*j
    u9 = j
    v9 = 0
    return [u0-v0, u1-v1, u2-v2, u3-v3, u4-v4, u5-v5, u6-v6, u7-v7, u8-v8, u9-v9], \
           [u0+v0, u1+v1, u2+v2, u3+v3, u4+v4, u5+v5, u6+v6, u7+v7, u8+v8, u9+v9]

P = [(i,d-i) for d in range(10) for i in range(d+1)]
POS = [[(P.index((i,j)),9-i-j) for i in range(10-j)] for j in range(10)]

def children(row):
    a = [shift([row[k]<<r for k,r in col]) for col in POS]
    for x in (0,1):
        b = [shift([a[j][x][i] for j in range(10-i)]) for i in range(10)]
        for y in (0,1):
            yield 2*x-1,2*y-1,[b[i][y][j] for i,j in P]

