"""Rational complete-Gamma integrals, not a positivity or Lean certificate.

Fixed-point interval endpoints are integers. No floating-point result enters
acceptance; floats are printed only to make the rational intervals readable.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import isqrt
import hashlib
import heapq
import json
import time

S = 10**40
BASE = Path(__file__).parent


def ceildiv(n, d):
    return -((-n)//d)


def box(q):
    q = F(q)
    return q.numerator*S//q.denominator, ceildiv(q.numerator*S, q.denominator)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def neg(x):
    return -x[1], -x[0]


def sub(x, y):
    return add(x, neg(y))


def mul(x, y):
    vals = [a*b for a in x for b in y]
    return min(vals)//S, ceildiv(max(vals), S)


def scale(x, q):
    q = F(q)
    if q < 0:
        return neg(scale(x, -q))
    return x[0]*q.numerator//q.denominator, ceildiv(x[1]*q.numerator, q.denominator)


def div(x, y):
    assert y[0] > 0
    return mul(x, (S*S//y[1], ceildiv(S*S, y[0])))


ZERO = box(0)
ONE = box(1)


@lru_cache(None)
def logq(q):
    q = F(q)
    assert q > 0
    if q < 1:
        return neg(logq(1/q))
    n = 0
    while q > 2:
        q /= 2
        n += 1
    z = box((q-1)/(q+1))
    z2 = mul(z, z)
    term, total = z, ZERO
    for j in range(50):
        total = add(total, scale(term, F(2, 2*j+1)))
        term = mul(term, z2)
    tail = div(scale(term, F(2, 101)), sub(ONE, z2))
    total = total[0], total[1]+tail[1]
    if n:
        total = add(total, scale(logq(F(2)), n))
    return total


def logbox(x):
    assert x[0] > 0
    return logq(F(x[0], S))[0], logq(F(x[1], S))[1]


@lru_cache(None)
def expq(q):
    q = F(q)
    if q < 0:
        return div(ONE, expq(-q))
    assert q <= 10
    x = box(q)
    total, term = ONE, ONE
    for k in range(1, 161):
        term = scale(mul(term, x), F(1, k))
        total = add(total, term)
    # After the 160th term, all successive ratios are <= q/161.
    tail = div(mul(term, x), sub(box(161), x))
    return total[0], total[1]+tail[1]


def sqrtq(q):
    q = F(q)
    n = isqrt(q.numerator*S*S//q.denominator)
    return n, n+1


@lru_cache(None)
def H(q):
    q = F(q)
    assert q > 0
    e = expq(q/2)
    return logbox(div(add(e, ONE), sub(e, ONE)))


def pi_box():
    def atan(q, n):
        a = sum(((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
        b = a + (-1)**n*q**(2*n+1)/F(2*n+1)
        return box(min(a, b))[0], box(max(a, b))[1]
    return sub(scale(atan(F(1, 5), 40), 16), scale(atan(F(1, 239), 12), 4))


def serialize(x):
    return {'lower': str(F(x[0], S)), 'upper': str(F(x[1], S)),
            'decimal_midpoint': (x[0]+x[1])/(2*S), 'decimal_width': (x[1]-x[0])/S}


R, N = F(10), 256
DELTA = R/N
J = 2048


def gamma_cells():
    # A(v)=pi^2/2-sum_j exp(-(j+1/2)v)/(j+1/2)^2, A(0)=0.
    cap = scale(mul(pi_box(), pi_box()), F(1, 2))
    values = [ZERO]
    for d in range(1, N+1):
        v = d*DELTA
        first, ratio = expq(-v/2), expq(-v)
        term, series = first, ZERO
        for j in range(J):
            series = add(series, scale(term, F(4, (2*j+1)**2)))
            term = mul(term, ratio)
        tail = scale(div(term, sub(ONE, ratio)), F(4, (2*J+1)**2))
        value = sub(cap, series)
        values.append((value[0]-tail[1], value[1]))
    cells = [scale(values[1], 2/DELTA)]
    cells += [scale(add(sub(values[d+1], scale(values[d], 2)), values[d-1]), 1/DELTA)
              for d in range(1, N)]
    assert max(x[1]-x[0] for x in cells) < S//10**28
    assert cells[0][0] > 0 and all(x[1] < 0 for x in cells[1:])
    return cells


def signed_arithmetic():
    nmax = 22026
    assert box(nmax)[1] < expq(10)[0] < expq(10)[1] < box(nmax+1)[0]
    sieve = bytearray(b'\x01')*(nmax+1)
    sieve[:2] = b'\x00\x00'
    for p in range(2, isqrt(nmax)+1):
        if sieve[p]:
            sieve[p*p::p] = b'\x00'*((nmax-p*p)//p+1)
    terms, ordinary, primitive, zeros = [], 0, [], 0
    for p in range(2, nmax+1):
        if not sieve[p] or (p*p > nmax and p % 5 != 1):
            continue
        roots = sum((x*x*x-x-1) % p == 0 for x in range(p))
        n, m = p, 1
        while n <= nmax:
            a = None
            if p == 5:
                if m % 2 == 0:
                    a = scale(logq(p), -F(1, 5**(m//2)))
                    primitive.append(n)
            elif n % 5 == 1:
                trace = 1 if p == 23 else (2 if roots == 3 or (roots == 1 and m % 2 == 0) or
                            (roots == 0 and m % 3 == 0) else (0 if roots == 1 else -1))
                if trace:
                    a = scale(div(logq(p), sqrtq(n)), -2*trace)
                    ordinary += 1
                else:
                    zeros += 1
            if a is not None:
                terms.append((n, a))
            n *= p
            m += 1
    assert len(terms) == 322 and ordinary == 319 and zeros == 316
    assert primitive == [25, 625, 15625]
    # In the normalized cell basis each signed shift occupies two diagonals.
    diag = [ZERO for _ in range(N)]
    for n, a in terms:
        r = scale(logq(n), 1/DELTA)
        floor = r[0]//S
        assert floor == r[1]//S
        frac = sub(r, box(floor))
        if floor < N:
            diag[floor] = add(diag[floor], scale(mul(a, sub(ONE, frac)), F(1, 2)))
        if floor+1 < N:
            diag[floor+1] = add(diag[floor+1], scale(mul(a, frac), F(1, 2)))
    return terms, diag


EPS = F(1, 2**20)


def singular_strip(center, a, b, left, right):
    # All strips lie within EPS of one pole. Upper/lower log moments are
    # integrated analytically; the other factor is monotone on this strip.
    def one_side(length):
        if length == 0:
            return ZERO
        L = logq(4/length)
        if a == b:
            moment = scale(add(add(mul(L, L), scale(L, 2)), box(2)), length)
            # 0 <= H(x)-log(4/x) <= x^2/48.
            error = add(scale(add(scale(L, F(1, 3)), box(F(1, 9))), length**3/24),
                        box(length**5/F(11520)))
            return moment[0], moment[1]+error[1]
        other = b if center == a else a
        distance = abs(other-center)
        moment = scale(add(L, ONE), length)
        moment = moment[0], moment[1]+box(length**3/F(144))[1]
        weight = H(distance+length)[0], H(distance-length)[1]
        return mul(moment, weight)
    # In our partition poles are removed separately on each side so the sign
    # of Phi(u-a)Phi(u-b) is constant on each one-sided strip.
    total = ZERO
    for lo, hi in ((left, center), (center, right)):
        if lo == hi:
            continue
        value = one_side(hi-lo)
        midpoint = (lo+hi)/2
        sign = 1 if (midpoint-a)*(midpoint-b) > 0 else -1
        total = add(total, value if sign > 0 else neg(value))
    return total


def midpoint_box(a, b, lo, hi):
    mid = (lo+hi)/2
    da, db = abs(mid-a), abs(mid-b)
    sign = 1 if (mid-a)*(mid-b) > 0 else -1
    value = scale(mul(H(da), H(db)), sign*(hi-lo))
    ma = min(abs(lo-a), abs(hi-a))
    mb = min(abs(lo-b), abs(hi-b))
    assert ma > 0 and mb > 0
    # H<=log(1+4/x), |H'|<=1/x, H''<=1/x^2+1/8.
    ha = logq(1+4/ma)[1]
    hb = logq(1+4/mb)[1]
    second = (F(1, ma*ma)+F(1, 8))*F(hb, S) + F(2, ma*mb) + \
             F(ha, S)*(F(1, mb*mb)+F(1, 8))
    error = box((hi-lo)**3*second/24)[1]
    return value[0]-error, value[1]+error


def boundary_gram(a, b, tolerance=F(1, 100000)):
    poles = sorted(set((a, b)))
    singular, points = ZERO, {F(0), R}
    exclusions = []
    for pole in poles:
        lo, hi = max(F(0), pole-EPS), min(R, pole+EPS)
        assert lo <= pole <= hi
        singular = add(singular, singular_strip(pole, a, b, lo, hi))
        exclusions.append((lo, hi))
        points.update((lo, hi))
    points = sorted(points)
    queue, lo_sum, hi_sum, counter = [], singular[0], singular[1], 0
    for lo, hi in zip(points, points[1:]):
        if any(lo >= l and hi <= r for l, r in exclusions):
            continue
        value = midpoint_box(a, b, lo, hi)
        heapq.heappush(queue, (-(value[1]-value[0]), counter, lo, hi, value))
        lo_sum += value[0]
        hi_sum += value[1]
        counter += 1
    while hi_sum-lo_sum > tolerance*S:
        _, _, lo, hi, old = heapq.heappop(queue)
        lo_sum -= old[0]
        hi_sum -= old[1]
        mid = (lo+hi)/2
        for l, r in ((lo, mid), (mid, hi)):
            value = midpoint_box(a, b, l, r)
            heapq.heappush(queue, (-(value[1]-value[0]), counter, l, r, value))
            lo_sum += value[0]
            hi_sum += value[1]
            counter += 1
        assert counter < 200000
    return (lo_sum, hi_sum), len(queue), singular


def main():
    started = time.monotonic()
    cells = gamma_cells()
    print('PASS: all 256 complete Gamma Toeplitz coefficients, width < 1e-28', flush=True)
    terms, arithmetic = signed_arithmetic()
    prior = json.loads((BASE/'r83-tail-certificate.json').read_text())
    a0 = box(F(prior['a0'][0]))[0], box(F(prior['a0'][1]))[1]
    complete = [add(c, v) for c, v in zip(cells, arithmetic)]
    complete[0] = add(complete[0], a0)
    rows = {}
    for i, j in ((0, 0), (0, 1), (0, 128), (128, 128), (127, 128), (128, 129)):
        value, panels, singular = boundary_gram(i*DELTA, j*DELTA)
        rows[f'{i},{j}'] = {**serialize(value), 'panels': panels,
                            'singular_strip_width': str(F(singular[1]-singular[0], S))}
        print('Gram', i, j, rows[f'{i},{j}'], flush=True)
    reflection_left = boundary_gram(127*DELTA, 128*DELTA)[0]
    reflection_right = boundary_gram(128*DELTA, 129*DELTA)[0]
    assert max(reflection_left[0], reflection_right[0]) <= min(reflection_left[1], reflection_right[1])
    # The actual normalized middle-cell Gamma action uses BOTH boundary jumps.
    kaa = boundary_gram(128*DELTA, 128*DELTA)[0]
    kbb = boundary_gram(129*DELTA, 129*DELTA)[0]
    kab = reflection_right
    action_norm = scale(sub(add(kaa, kbb), scale(kab, 2)), 1/DELTA)
    assert action_norm[0] > 0
    report = {
        'status': 'pass', 'scope': 'complete cell entries and selected complete boundary Gram integrals; no Schur positivity or Lean result',
        'support': str(R), 'cells': N, 'gamma_exponential_cutoff_for_primitives': J,
        'gamma_diagonals': [serialize(x) for x in cells],
        'signed_arithmetic_term_count': len(terms), 'primitive_displacements': [25, 625, 15625],
        'complete_signed_form_diagonals': [serialize(x) for x in complete],
        'a0_source_json_sha256': hashlib.sha256((BASE/'r83-tail-certificate.json').read_bytes()).hexdigest(),
        'boundary_gram': rows, 'middle_cell_complete_gamma_action_squared_norm': serialize(action_norm),
        'elapsed_seconds': time.monotonic()-started,
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (BASE/'r85-complete-integrals.json').write_text(json.dumps(report, indent=2)+'\n')
    print('PASS', json.dumps({k: report[k] for k in ('middle_cell_complete_gamma_action_squared_norm', 'elapsed_seconds')}), flush=True)


if __name__ == '__main__':
    main()
