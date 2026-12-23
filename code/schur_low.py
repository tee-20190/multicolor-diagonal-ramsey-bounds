"""Two lower-tilt witnesses with a direct test at a signed unit vector."""
from low_primary import certify, require

def check(data):
    require(type(data) is list and len(data)==2)
    for n,row in enumerate(data,4):
        require(type(row) is dict and 0<len(row)<=120)
        require(all(type(k) is str and len(k)==n and set(k)<=set('0123456789')
                    and type(v) is int and v>0 for k,v in row.items()))
        c = 347 if n==4 else 214
        value = sum(v*sum((-1)**int(i) for i in k) for k,v in row.items())
        require(value <= n*(800-c)*10**23)
    return certify(data[0],4) and certify(data[1],5)
