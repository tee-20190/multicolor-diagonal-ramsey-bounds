"""Independent recount of lower-tilt witnesses."""
from itertools import permutations
from math import prod, factorial
from low_rebuild import gate, recount

def check(data):
    gate(type(data) is list and len(data)==2)
    for n,row in enumerate(data,4):
        gate(type(row) is dict and 1<=len(row)<=120)
        gate(all(type(k) is str and len(k)==n and k.isascii() and k.isdigit()
                 and type(w) is int and w>0 for k,w in row.items()))
        s = sum(w*(-1)**t[0] for k,w in row.items() for t in permutations(map(int,k)))
        gate(s <= (453 if n==4 else 586)*factorial(n)*10**23)
    return recount(data[1],5) and recount(data[0],4)
