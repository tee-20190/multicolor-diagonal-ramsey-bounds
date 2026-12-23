"""Cross-multiplied checks using the values at the original endpoint."""


def check(data=None):
    if data is not None:
        if type(data) != list or tuple(data) != (36, 14) or any(type(x) != int for x in data):
            raise ValueError("bad barrier exponents")
    n, c = 68719476736, 16384
    length, cost = n.bit_length()-1, c.bit_length()-1
    small, big = 18, 27
    equalities = (
        (1 << length)-n, (1 << cost)-c, length-36, cost-14,
        2*small-length, 4*big-3*length, 512**4-n, 262144**2-n,
        512**3 - (1 << 27), 96-2*48, 6-4-1-1,
        128-16*8, 256-32*8, 256-16*16,
    )
    margins = (
        4-3, 32+24+9-64, n-8, (2*small-1)*n*n - 8,
        n-big*(c-2), c-2-8-2000, n-1000*big,
        512-17*big, 512-4, (1 << 27)-2160000,
        1250-730, n-104976, 56*n*small-64,
        length-32, 262144-256, 2*n-1-c, c-6144,
    )
    if any(equalities) or min(margins) <= 0:
        raise ValueError("failed barrier recount")
    # Bounds after clearing the powers-of-two denominators.
    rt, limit = 262144, 281474976710656
    identities = (
        rt*rt - n, limit - (1 << 48), (1 << 34)*c-limit,
        5000*64-320000, 9*3-27,
    )
    slacks = (
        25-18, n-768-2560*(n >> 24), 2*rt-3-10*(rt >> 17),
        rt-139968, rt-4, n-216, (1 << 26)-34560000,
        limit-(1 << 28), n*n-729*(1 << 29),
        n*n*64-27*n-19683*(1 << 34), n*limit-8, n**4-8,
    )
    if any(identities) or min(slacks) <= 0:
        raise ValueError("failed entropy projection recount")
    return True
