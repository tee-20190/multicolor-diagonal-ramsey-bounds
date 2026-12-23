"""Separate directed evaluation of the profile, including all past supports."""
from math import isqrt
from fractions import Fraction


def guard(condition):
    if not condition:
        raise ValueError("invalid stacked profile")


unit = 10**34
denominator = 10**15


def mass(t):
    """Upper bound on exp(-t) via an alternating series and squaring."""
    guard(0 <= t <= 12)
    part = acc = unit
    for i in range(1, 33):
        part = part * t.numerator // (t.denominator * 32 * i)
        acc += part if i % 2 == 0 else -part
    acc += 2000
    for i in range(5):
        acc = (acc*acc + unit-1)//unit
    return Fraction(acc, unit)


def loghi(t):
    guard(0 < t)
    arg = t if t >= 1 else 1/t
    guard(arg <= 10**6)
    v = (unit * arg.numerator) // arg.denominator
    for i in range(6):
        v = isqrt(unit*v)
    q = unit-(unit**2+v-1)//v
    guard(0 <= 4*q <= unit)
    value = 0
    for i in range(56, 0, -1):
        value = (value+unit//i)*q//unit
    return Fraction((64 if t >= 1 else -64)*value+10**6, unit)


def test_line(h, values):
    slope, w, red, old, p, y, z, extra, grey, free = values
    guard(0 < w < 1 and 0 < p < 1 and 0 < y < 1 and 0 < z < 1)
    guard(slope > loghi(1/(1-h*p)) if h*p < 1 else False)
    guard(mass(red-old) + mass(extra-old) < 1)
    guard(h != 1 or (grey == old == 0))
    guard(w*(red-loghi(1/p)) > (1-w)*(loghi(1/(1-y))+y/z-y))
    a = 1-(1-p)*(1-z)
    cost = a*loghi(a/p)+(1-a)*loghi((1-a)/(1-p))
    rem = (1-y)*(1-z)-loghi(((h-1)*mass(grey)+mass(free))/y)
    guard((1-w)*rem > w*cost)


def check(data):
    guard(type(data) is list and len(data) == 4)
    last = []
    for h in range(1, 5):
        cells = data[h-1]
        guard(type(cells) is list and len(cells) == 1+171+180*(4-h))
        for j, entry in enumerate(cells):
            guard(type(entry) is list and len(entry) == (2 if j == 0 else 10))
            guard(all(type(n) is int and 0 <= n <= 12*denominator for n in entry))
        f0, slope0 = (Fraction(v, denominator) for v in cells[0])
        guard(h*mass(f0/h)+mass(slope0) < 1)
        nodes = [(0, 180*cells[0][0])]
        total = nodes[0][1]+9*cells[0][1]
        nodes.append((9, total))
        for j, entry in enumerate(cells[1:], 9):
            values = [Fraction(v, denominator) for v in entry]
            test_line(h, values)
            slope, w, book, _, _, _, _, extra, other, rest = values
            cost = w*extra + (1-w)*rest
            endpoint = j+(cost > slope)
            total += entry[0]
            nodes.append((j+1, total))
            height = Fraction(total, denominator) - (j+1-endpoint)*slope
            allowance = (height-cost*endpoint-180*(1-w)*(h-1)*other)/w-180*book
            budget = allowance * denominator
            cutoff = budget.numerator // budget.denominator
            cutoff -= (budget.denominator == 1)
            guard(cutoff >= 0)
            guard(all(v <= cutoff + i*entry[3] for i, v in last))
            if j+1 == 180 and h in (3, 4):
                guard(total == (985502622919100188 if h == 3 else 1446030039856607826))
                gamma = Fraction(54751 if h == 3 else 80336, 10000)
                c = Fraction(2387, 10) if h == 3 else Fraction(3083)
                guard(Fraction(total, 180*denominator) < gamma and gamma+loghi(1/c) < 0)
        last = nodes
    return True
