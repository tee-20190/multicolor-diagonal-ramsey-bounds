"""Recount by clearing denominators at the endpoint."""
def check(data=None):
    if data is not None:
        if type(data) != list or tuple(data) != (36,14,26) or any(type(x)!=int for x in data):
            raise ValueError("bad construction parameters")
    r = 68719476736
    b, v, alpha, g = 16384, 8192, 1048576, 67108864
    j = 17179869184
    u, w = 18, 27
    equalities = (
        r-(1<<36), b-(1<<14), g-(1<<26), alpha-(1<<20),
        64*b-alpha, g-4096*b, b-2*v, b*alpha-j, j-(1<<34),
        2*u-36, 4*w-108, 4*14-56, 2*6-12, 6-5-1,
        3+1+2+4-10, 2*3+1-7, 288+7-295, 2*g-(1<<27), 4*g-(1<<28),
        3-1-2, 64*b*b-j, 4*j-r,
    )
    slacks = (
        g-alpha, g-7, 4-3, 32+24+9-64,
        u-1, 14*u-12*u-2, 1024-784, v*u-112, v-2058,
        r**3-j*14348907, 3*b-4*(v+1024), b*324-8,
        5*r-16, r*r-2916*g, g-2, g*(u-2)-2, r-4,
        32-2-16, 16*64-4*194,
        4096-4*(9*64+295), 2**30*r**3*u-8, 256-243, 63-32,
    )
    if any(equalities) or min(slacks) <= 0:
        raise ValueError("failed construction recount")
    return True
