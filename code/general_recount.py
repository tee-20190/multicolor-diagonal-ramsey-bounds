"""Second check of GENERAL.md after clearing all denominators."""


def check(data=None):
    params = (10000000, 600, 40000000)
    if data is not None:
        if type(data) is not list or tuple(data) != params or any(type(x) != int for x in data):
            raise ValueError("bad general certificate")
    g, b, q = params
    # Positive slacks for the most restrictive r=2, with log 2 > 1/2.
    positive = (
        3**7 - 2**11, 2*q - 1000, 1000 - 35,
        14*5 - 6*11, 6*g - 5*g, 2**24 - g, 4*g - 27*b,
        5*25 - 3*36, 2*b - 5*224,
        2*5 - 3*3, 6*3 - 8*2,
        2*g - 100*8*b, 100 - 81 - 1,
    )
    exact = (2*q-80000000, q-4*g, 40*9-8*45, 100*45*b*b-162*g)
    if min(positive) <= 0 or any(exact):
        raise ValueError("general scalar bound failed")
    return True
