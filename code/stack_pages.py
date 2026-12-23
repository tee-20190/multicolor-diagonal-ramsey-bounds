"""Independent page test by secants from a query rather than constructing a hull."""
from functools import lru_cache
from boot_recount import nodes, M
from root_bounds import require

BASE = 10**8


def page_nodes(retained, boot):
    if boot is not None:
        limit = 4*M
        pairs = []
        for x, y in nodes(boot):
            if x > limit:
                a, b = pairs[-1]
                if a < limit:
                    pairs.append((limit, b+(limit-a)*((y-b)//(x-a))))
                break
            pairs.append((x,y))
        return M*M//BASE, [(x*(M//BASE),y) for x,y in pairs]
    f0, slope = retained[0]
    values = [180*f0]
    for gradient in [slope]*9 + [row[0] for row in retained[1:]]:
        values.append(values[-1] + gradient)
    return 180*10**7, [(j*10**7,y) for j,y in enumerate(values)]


def pages(retained, earlier, boot=None):
    choices = [page_nodes(retained, None)]
    if boot is not None:
        choices.append(page_nodes(retained, boot))
    height = 180*10**12
    require(all(height%unit == 0 for unit,_ in choices))
    @lru_cache(None)
    def intercept(x):
        return min(max(y-j*x for j, y in values)*(height//unit)
                   for unit, values in choices)

    points = [(x, y*height) for x, y in earlier]
    for j in range(1, 240):
        x = j*(BASE//50)
        points.append((x, intercept(x)))

    @lru_cache(None)
    def covers(L, D):
        # L and D in units of 10**(-8). Heights below use 1/(height*BASE).
        target = D*height
        low = high = None
        for x, y in points:
            if x == L:
                if y <= target:
                    return True
            elif x < L:
                if low is None or (target-y)*low[1] > low[0]*(L-x):
                    low = target-y, L-x
            elif high is None or (y-target)*high[1] < high[0]*(x-L):
                high = y-target, x-L
            if low and high and low[0]*high[1] >= high[0]*low[1]:
                return True
        return target >= intercept(L)
    return covers


# m, active tilt, inactive tilt, coefficient, ceiling, threshold, weight limit
PROFILES = (
    (1,0,0,0,0,100000,150000000),
    (2,3213500,5334900,9087300,8509000,2500000,34000000),
    (2,1988400,3868250,7606520,6881200,2500000,34000000),
    (2,1600000,3200000,6900000,5925000,1400000,45000000),
    (2,2400000,4400000,8200000,7570000,1400000,45000000),
    (3,3100000,0,0,7300000,2400000,34000000),
    (3,2000000,3400000,6040000,5370000,1400000,45000000),
    (3,2400000,3800000,7100000,6200000,1400000,45000000),
    (4,2300000,3200000,5400000,4660000,1600000,50000000),
    (5,2200000,0,0,3180000,1480000,55000000),
    (5,1700000,0,0,2120000,1480000,60000000),
    (4,1800000,2700000,3900000,3450000,1600000,60000000),
)
