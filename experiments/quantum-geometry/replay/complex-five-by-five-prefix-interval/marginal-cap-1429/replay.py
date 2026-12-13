from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, prod
import json

TRIAL = Q(1429, 100)
M = TRIAL / 5
FIFTH = Q(21, 100)
GAMMA = 2 - 4 * FIFTH / (1 + 4 * FIFTH)
K, BETA = GAMMA / 54, 5 * GAMMA / 216
PAIRS = tuple(combinations(range(5), 2))

def roots(value):
    scale = 10**12
    squared = value.numerator * scale**2
    n = isqrt(squared // value.denominator)
    lower, upper = Q(n, scale), Q(n+1, scale)
    assert lower**2 <= value < upper**2
    return lower, upper

def rectangle(a, b, upper):
    lo1, hi1 = roots(a*b)
    lo2, hi2 = roots((1-a)*(1-b))
    return max(0, 2 - 2 * max(0, lo1-hi2 if upper else hi1-lo2))

def elementary(x, deg):
    return sum(prod(part) for part in combinations(x, deg))

def defect(x):
    return 2 * elementary(x, 2) - 4 * sum(x) + 6

def score(x):
    return defect(x) + K * elementary(x, 4)

def budget(y):
    return Q(25, 24) * (Q(71, 125)**2 - y*y)

def intervals(bounds, n):
    a, b = bounds
    endpoints = [a + (b-a) * j/n for j in range(n+1)]
    return list(zip(endpoints, endpoints[1:]))

def bounds(y, z, fourth, fifth, r, h):
    yl, yh = y
    zl, zh = z
    d4, e4 = fourth
    d5, e5 = fifth
    tl, th = M-yh+zl, M-yl+zh
    lo = (tl-2-e4-e5, d4, d5)
    hi = (th-2*r-d4-d5, e4, e5)
    assert 0 < d5 <= d4 <= e4 < lo[0] <= hi[0] < r <= 1
    assert d5 <= e5 <= e4 and r+d5 > 1
    pack = (Q(1), Q(1), tl-2-d4-d5, d4, d5)
    assert all(a >= b for a, b in zip(pack, pack[1:]))
    S = score(pack)

    coeff = tuple((1+h+r)/(2*(1+h-x)) for x in lo)
    H = 8*(1+(1-r)/h)
    Zcap = 4*(1-r)
    caps = tuple(2*rectangle(r, x, True) for x in lo)
    pivot = coeff[0]
    correction = sum((pivot-c)*cap for c, cap in zip(coeff, caps))
    assert min(coeff) > Q(1, 2)
    upper = 2 + Zcap + (H + correction)/(2*pivot)

    omega = r*r*d5
    weight12 = prod(lo)
    weights = (r*d4*d5, r*lo[0]*d5, r*lo[0]*d4)
    deficits = tuple(omega-w for w in weights)
    assert omega >= weight12 and min(deficits) >= 0
    prices = (Q(0), *(a/c for a,c in zip(deficits,coeff)))
    saving = min(price*H + sum(max(0,a-price*c)*cap
                               for a,c,cap in zip(deficits,coeff,caps))
                 for price in prices)
    exterior = (omega*(TRIAL-5) - (omega-weight12)*Zcap - saving
                + sum(w*(1-x) for w,x in zip(weights,hi)))
    assert exterior >= 0
    out = {'y': y, 'z': z, 'x4': fourth, 'x5': fifth, 'x3': (lo[0],hi[0]),
           'marginal_upper': upper, 'derivative_floor': exterior}
    for name, credit in [('score', Q(0)), ('joint', BETA*exterior)]:
        slack = budget(yl)-S-credit
        radicand = Q(3, 2)*yh*yh + Q(18, 25)*max(0, slack)
        cap_deficit = 2*M-upper
        assert cap_deficit > 0
        out[name+'_lower'] = 2*M-roots(radicand)[1]
        out[name+'_gap'] = out[name+'_lower']-upper
        out[name+'_squared_gap'] = cap_deficit**2-radicand
        out[name+'_haar_slack_upper'] = slack
    return out

def box(y, z, tails, r, h, n, primary):
    cube = min(defect([Q(1)]*j + [FIFTH]*(5-j)) for j in range(6))-budget(y[0])
    assert cube > 0
    assert all(defect([Q(1)]*j + [Q(0)]*(5-j)) >=
               2*elementary([Q(1)]*j + [Q(0)]*(5-j), 4)
               - 4*elementary([Q(1)]*j + [Q(0)]*(5-j), 5)
               for j in range(6))
    cells = []
    for yc, zc, t4, t5 in product(intervals(y,n), intervals(z,n), intervals(tails,n), intervals(tails,n)):
        if t4[1] < t5[0]:
            continue
        # Tighten the intervals using x4 >= x5, retaining all equality faces.
        t4 = max(t4[0],t5[0]), t4[1]
        t5 = t5[0], min(t5[1],t4[1])
        cells.append(bounds(yc, zc, t4, t5, r, h))
    assert len(cells) == n*n*(n*n - (n-1)*(n-2)//2)
    assert min(row[primary+'_gap'] for row in cells) > 0
    assert min(row[primary+'_squared_gap'] for row in cells) > 0
    return {
        'cells': len(cells), 'cube_gap': cube,
        'score_only_positive_cells': sum(row['score_gap'] > 0 for row in cells),
        'negative_joint_haar_slack_cells': sum(row['joint_haar_slack_upper'] < 0 for row in cells),
        'minimum_score_cap_gap': min(row['score_gap'] for row in cells),
        'minimum_joint_cap_gap': min(row['joint_gap'] for row in cells),
        'minimum_squared_primary_gap': min(row[primary+'_squared_gap'] for row in cells),
        'worst_margin_cell': min(cells, key=lambda row: row[primary+'_gap']),
    }

def control(fifth, c, g, side, charged_loss):
    y, z = Q(3,10), Q(5967,100000)
    T = M-y+z
    x = (Q(1), Q(1), T-2-2*fifth, fifth, fifth)
    n = dict(zip(PAIRS, (Q(0),c,g,g,c,g,g,side,side,Q(0)), strict=True))
    n[3,4] = TRIAL-5-sum(n.values())
    for (i,j), mass in n.items():
        loss = charged_loss if (i,j) in ((0,3),(1,4)) else 0
        assert 0 <= mass <= rectangle(x[i],x[j],False)-2*loss
        assert mass/2 <= 1
    diag = tuple(1-a for a in x)
    assert sum(n.values()) + sum(diag) == TRIAL-T
    rows = [1+sum(value for ij,value in n.items() if i in ij)/2 for i in range(5)]
    assert sum(rows) == TRIAL
    diag_spread = sum((a-M)**2 for a in rows)
    hi = Q(5,4)*y*y
    side_spread = max(hi,diag_spread)
    # Each such spread is compatible with a positive marginal with this diagonal.
    assert (side_spread-diag_spread)/2 < min(rows)**2
    delta = 2*(side_spread-hi)
    rank_two = sum(rows[:2])
    threshold = 2*M-roots(Q(6,5)*side_spread)[0]
    assert rank_two > threshold
    assert (M-T)**2 <= y*y
    off = sum(prod(x[k] for k in range(5) if k not in pair)*value for pair,value in n.items())
    principal = prod(x[1:])*sum(b/a for a,b in zip(x,diag))
    reserve = budget(y)-score(x)-BETA*(off+principal)-Q(5,6)*delta
    assert reserve > 0
    # Symmetry makes each one-index row or column phase LHS half the pool.
    def phase(h):
        return 2*c*(1+h+x[0])/(2*(1+h-x[2]))+4*g*(1+h+x[0])/(2*(1+h-x[3]))
    return {'y': y, 'z': z, 'x': x, 'rows': rows, 'rank_two': rank_two,
            'pair_masses': {f'{i+1}{j+1}': v for (i,j),v in n.items()},
            'diagonal_masses': diag, 'diag_spread': diag_spread,
            'side_spread': side_spread, 'delta': delta, 'haar_reserve': reserve,
            'phase_limit': phase(Q(0)), 'phase_at_1_over_125': phase(Q(1,125)),
            'charge_on_14_and_25': charged_loss}

def qs(a,b):
    return Q(a),Q(b)

def serial(value):
    if isinstance(value, Q):
        return str(value)
    raise TypeError(type(value))

Y, Z = qs('.295','.305'), qs('.055','.065')
inner = box(Y, Z, qs('.12','.13'), Q('.99999'), Q('.003'), 1, 'score')
outer = box(Y, Z, qs('.12','.137'), Q('.9999'), Q('.008'), 8, 'joint')
assert inner['minimum_score_cap_gap'] > Q(1,200)
assert outer['minimum_joint_cap_gap'] > Q(7,1000)
inside = control(Q('.12'), Q('.755'), Q('1.3025'), Q('1.285'), Q(1,1000))
outside = control(Q('.001'), Q('.38'), Q('1.48'), Q('1.305'), Q(1,200))
assert inside['phase_at_1_over_125'] > 8 and inside['haar_reserve'] > Q(1,200)
assert outside['phase_limit'] < 8 and outside['haar_reserve'] > Q(1,125)
print(json.dumps({'inner': inner, 'outer': outer, 'inside': inside, 'outside': outside},
                 default=serial, sort_keys=True))
