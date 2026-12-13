"""Directed rational replay for the Chapter 39 low-tail cover."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from json import dumps
from math import isqrt

TAU = Q(1429, 100)
Y = Q(147, 500), Q(153, 500)
Z = Q(11, 200), Q(13, 200)
SEAM = Q(57, 500)
FOURTH = Q(137, 1000)
# Each row is (head lower endpoint, fifth lower endpoint, dilation radius).
PANELS = tuple(tuple(map(Q, row)) for row in (
    ('1', '.074', '1.0001'),
    ('.99999', '.076', '1.002'),
    ('.9999', '.082', '1.007'),
    ('.9995', '.094', '1.015'),
    ('.999', '.104', '1.02'),
    ('.9985', '.112', '1.03'),
))
SCALES = (1, 1, 7, 7, 1, 2)
ROOT_SCALE = 10**12


def roots(value):
    n = isqrt(value.numerator * ROOT_SCALE**2 // value.denominator)
    lower, upper = Q(n, ROOT_SCALE), Q(n + 1, ROOT_SCALE)
    assert lower**2 <= value < upper**2
    return lower, upper


def rectangle(a, b):
    product_lower = roots(a*b)[0]
    deficit_upper = roots((1-a)*(1-b))[1]
    return 2 - 2*max(0, product_lower-deficit_upper)


def restricted(box):
    y, z, (a, b), (r, s), (f, g), (p, q) = box
    if b < r or g < p:
        return None
    return y, z, (max(a,r),b), (r,min(s,b)), (max(f,p),g), (p,min(q,g))


def compare(box, k):
    (yl,yh), (zl,zh), (lo1,hi1), (lo2,hi2), (lo4,hi4), (lo5,hi5) = box
    lo3 = TAU/5-yh+zl-hi1-hi2-hi4-hi5
    hi3 = TAU/5-yl+zh-lo1-lo2-lo4-lo5
    assert 0 <= lo5 <= lo4 <= hi4 < lo3 <= hi3 < lo2 <= lo1 <= 1

    # Physical Haar bound evaluated at the lower latitude of the cell.
    budget = Q(4,3)*(3-TAU/5)**2-yl**2/12
    gamma = 2-Q(4,25)*(3+Q(25,2)*budget)
    coefficient = Q(1,10)+gamma/180
    assert budget > 0 and coefficient > 0
    necessary_L = 2*TAU-18-Q(3,2)*budget/coefficient

    h = k**2-1
    rho = roots(lo5)[0]/k
    radical_upper = roots(1+rho**2)[1]
    charge = (3+(radical_upper-rho)**2)*(2+(2-lo1-lo2)/h)
    tails = lo3, lo4, lo5
    costs = tuple(k*(k+roots(lo2)[0])/(2*(k**2-x)) for x in tails)
    caps = tuple(rectangle(lo1,x)+rectangle(lo2,x) for x in tails)
    pair = min(rectangle(lo1,lo2), 2*(2-lo1-lo2))

    # Positive dual prices certify upper bounds even if costs or caps are slack.
    bounds = {
        j: p*charge+sum(max(0,1-p*c)*v for c,v in zip(costs,caps,strict=True))
        for j,p in zip((0,3,4,5), (Q(0), *(1/c for c in costs)), strict=True)
    }
    active = min(bounds, key=bounds.get)
    return necessary_L-4-2*pair-bounds[active], active


def cover_panel(head, fifth, k):
    pending = [((Y, Z, (head,Q(1)), (head,Q(1)), (fifth,FOURTH), (fifth,SEAM)),0)]
    counts, minima = Counter(), {}
    max_depth = 0
    while pending:
        box, depth = pending.pop()
        max_depth = max(max_depth,depth)
        cell = restricted(box)
        if cell is None:
            counts['empty'] += 1
            continue
        gap, price = compare(cell,k)
        # Record a rational downward enclosure of the actual certified gap.
        margin = Q((gap*10**6).__floor__(),10**6)
        if margin > 0:
            counts[str(price)] += 1
            if 'margin' not in minima or margin < minima['margin']:
                minima = {'margin':margin,'cell':cell,'price_index':price}
            continue
        assert depth < 22, (head,fifth,k,cell,gap)
        axis = max(range(6),key=lambda j:(cell[j][1]-cell[j][0])*SCALES[j])
        lo, hi = cell[axis]
        assert lo < hi
        mid = (lo+hi)/2
        for face in ((mid,hi),(lo,mid)):
            pending.append((cell[:axis]+(face,)+cell[axis+1:],depth+1))
    assert minima
    return {'x2_lower':head,'x5_lower':fifth,'radius':k,'counts':dict(counts),
            'max_depth':max_depth,'minimum':minima}


def zero_tail_control():
    """Feasible scalar trace/charge data at the double-zero face."""
    y,z = Q(3,10),Q(3,50)
    third = TAU/5-y+z-2
    squares = (Q(1),Q(1),third,Q(0),Q(0))
    head_tail = Q(329,400)
    last_pair = Q(71,200)
    b = (
        (0,0,0,head_tail,head_tail),
        (0,0,0,head_tail,head_tail),
        (0,0,1-third,1,1),
        (head_tail,head_tail,1,0,last_pair),
        (head_tail,head_tail,1,last_pair,0),
    )
    physical = tuple(x+sum(row) for x,row in zip(squares,b,strict=True))
    assert physical == (Q(529,200),Q(529,200),3,3,3)
    assert sum(physical) == TAU and all(0 <= p <= 3 for p in physical)
    assert all(0 <= b[i][i] <= 1-squares[i] for i in range(5))
    for i in range(5):
        for j in range(i+1,5):
            # Nonzero pair masses join at least one zero singular square.
            assert (squares[i]*squares[j] == 0 and b[i][j]+b[j][i] <= 2) or b[i][j]+b[j][i] == 0

    coefficient_spread = Q(5,4)*y*y
    side_spread = sum((p-TAU/5)**2 for p in physical)
    delta = 2*(side_spread-coefficient_spread)
    physical_mean = Q(2,3)*(3-TAU/5)**2-coefficient_spread/30
    coefficient_mean = physical_mean-delta/30
    assert 0 <= delta and 0 <= coefficient_mean <= physical_mean
    assert Q(0) <= 1-4*z/(5*y) <= 1
    # Fourth-minor derivatives each use the three positive base indices.
    derivative = third*(b[3][3]+b[4][4]+b[3][4]+b[4][3])
    fifth_cap = Q(21,100)
    gamma = 2-4*fifth_cap/(1+4*fifth_cap)
    haar = Q(25,24)*(Q(71,125)**2-y*y)
    haar_reserve = haar-(5*gamma/216)*derivative-Q(5,6)*delta
    assert haar_reserve > 0
    assert (2*TAU/5-sum(physical[:2]))**2 == Q(6,5)*side_spread
    # At either head, four equal orthogonal even columns occur at j=4,5.
    # Their weight (k+1)/(2k) <= 1 for k>=1 and their harmonic is zero.
    charge_upper = 4*head_tail
    assert head_tail < 1 and charge_upper < 4
    leading_pool = 2*sum(physical[:2])
    assert leading_pool == 2*TAU-18
    # The rectangle-plus-charge relaxation allows N4=N5=4, N3=0.
    # Its limiting minimum upper bound at k down to 1 is exactly 12.
    pivot_at_one = 1/(1-third)
    limit = 4 + 8/pivot_at_one + 8*(1-1/pivot_at_one)
    assert limit == 12 and leading_pool < limit
    return {'y':y,'z':z,'x':squares,'transverse_masses':b,'each_physical_diagonal':physical,
            'h_C':coefficient_spread,'h_L_and_h_R':side_spread,'Delta':delta,
            'A_C':coefficient_mean,'A_L_and_A_R':physical_mean,
            'each_head_even_trace_upper_all_radii':charge_upper,
            'each_head_harmonic':0,'best_rectangle_charge_upper_all_radii':limit,'L':leading_pool,'D4':derivative,'haar_reserve':haar_reserve}


def main():
    assert PANELS[2][0] == Q(9999,10000) and PANELS[2][1] < Q(17,200)
    assert all(Q(0)<fifth<SEAM<=FOURTH<1 and 1<k for _,fifth,k in PANELS)
    assert all(h1>h2 and f1<f2 for (h1,f1,_),(h2,f2,_) in zip(PANELS,PANELS[1:]))
    sample = (Q(1),Q(9999,10000),Q(3981,10000),Q(11,100),Q(11,100))
    assert sum(sample) == TAU/5-Q(3,10)+Q(3,50)
    assert Q(19,200) < sample[4] < SEAM and sample[4] >= PANELS[2][1]
    receipt = dumps({'panels':[cover_panel(*panel) for panel in PANELS],
                 'landed_cap':{'x5_lower':SEAM,'x4_upper':FOURTH,'x2_lower':0},
                 'strict_extension_sample':{'y':Q(3,10),'z':Q(3,50),'x':sample},
                 'zero_tail_control':zero_tail_control()}, default=str, indent=2,sort_keys=True) + "\n"
    assert sha256(receipt.encode()).hexdigest() == "acc7a719ffe918a1f4a520610f9445e08bc8d95053b711ea947c89fa7b540ed2"
    print("Exact charged tail panels verified.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    main()
