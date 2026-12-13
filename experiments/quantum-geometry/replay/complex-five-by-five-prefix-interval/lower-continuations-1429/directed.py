"""Exact directed completion and witness floors for the canonical mixed reserve."""
from functools import lru_cache
from heapq import heappop, heappush
from math import comb
import canonical as c
from canonical import Q

ACCURACY = Q(1, 10**8)


def product(*polynomials):
    out = (Q(1),)
    for polynomial in polynomials:
        coefficients = [Q(0)] * (len(out) + len(polynomial) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(polynomial):
                coefficients[i+j] += a*b
        out = tuple(coefficients)
    return out


def add(a, b):
    return tuple(x+y for x, y in zip(a+(0,)*len(b), b+(0,)*len(a)))[:max(len(a), len(b))]


def bernstein(power, left, right, degree):
    assert len(power) <= degree+1
    local = [sum(power[j]*comb(j, i)*left**(j-i) for j in range(i, len(power)))
             * (right-left)**i for i in range(degree+1)]
    return tuple(sum(local[i]*Q(comb(j, i), comb(degree, i)) for i in range(j+1))
                 for j in range(degree+1))


def halves(coefficients):
    left, right = [], []
    while coefficients:
        left.append(coefficients[0])
        right.append(coefficients[-1])
        coefficients = tuple((a+b)/2 for a, b in zip(coefficients, coefficients[1:]))
    return tuple(left), tuple(reversed(right))


@lru_cache(maxsize=32768)
def completion_certificate(rho, price, lower):
    cutoff = c.CUTOFF
    if lower >= cutoff:
        return price*lower, None, 0, price*lower
    if rho*(1-cutoff) <= 2*cutoff:
        return None
    assert 0 <= lower < cutoff and 0 < price < c.OMEGA*(1-cutoff)
    p = (1, -1)
    d = (0, 1)
    q = (c.OMEGA-price, -c.OMEGA)
    m = c.ALPHA*c.GAMMA
    denominator = add(product((c.GAMMA, 3*c.ALPHA-c.GAMMA), q, p, p),
                      product((m,), d, d, (Q(5,2), -Q(3,2)), (Q(5,2), -Q(3,2))))
    v = (rho, -rho-2)
    numerator = add(product((m,), q, p, p, v, v), product((price,), d, denominator))
    n = bernstein(numerator, lower, cutoff, 6)
    den = bernstein(denominator, lower, cutoff, 6)
    assert min(den) > 0
    tail = price*cutoff
    assert n[0]/den[0] == price*lower+c.coefficient(rho, price, lower)
    assert n[-1]/den[-1] == tail+c.coefficient(rho, price, cutoff)
    best = min(tail, n[0]/den[0], n[-1]/den[-1])
    queue = []

    def push(a, b, top, bottom):
        floor = min(x/y for x, y in zip(top, bottom))
        heappush(queue, (floor, a, b, top, bottom))

    push(lower, cutoff, n, den)
    cuts = 0
    while queue[0][0] < best - ACCURACY:
        _, a, b, top, bottom = heappop(queue)
        mid = (a+b)/2
        nl, nr = halves(top)
        dl, dr = halves(bottom)
        best = min(best, nl[-1]/dl[-1])
        push(a, mid, nl, dl)
        push(mid, b, nr, dr)
        cuts += 1
    floor, a, b, *_ = queue[0]
    if floor >= tail:
        return tail, None, cuts, best
    assert 0 < floor <= best <= floor+ACCURACY
    return floor, (a,b), cuts, best


@lru_cache(maxsize=32768)
def completion(rho, price, lower):
    result = completion_certificate(rho, price, lower)
    if result is None:
        return c.completion(rho, price, lower)
    floor, interval, _, _ = result
    # Round downward so the mixed ledgers retain moderate denominators.
    return Q(floor*c.SCALE//1, c.SCALE), interval


def witness_quadratic(q, m, s, error):
    # Use the derivative sign to choose a rational supporting slope.
    # The quadratic certificate requires only t >= 0 and q > 2*m*t*s.
    lo, hi = Q(0), Q(1)
    for _ in range(14):
        beta = (lo+hi)/2
        amplitude = max(Q(0), s*(1-beta**2)-error*beta)
        if q*beta < m*(2*s*beta+error)*amplitude:
            lo = beta
        else:
            hi = beta
    t = min(max(Q(0), s*(1-hi**2)-error*hi), q/(4*m*s))
    quadratic = q-2*m*t*s
    assert quadratic > 0
    return max(Q(0), m*(2*t*s-t*t)-(m*t*error)**2/quadratic)


@lru_cache(maxsize=32768)
def adaptive_witness_direction(fl, D, price, overlap):
    s = c.checked_root_floor(fl)
    assert s > 0
    tail = Q(2,5)
    step = Q(1,5120)
    best = price*(tail-D)
    pending = [(D,tail)]
    while pending:
        left, right = pending.pop()
        base = price*(left-D)
        if base >= best:
            continue
        p = 1-right
        q, m = c.OMEGA*p-price, c.GAMMA*p
        assert q > 0 and m > 0
        error = overlap+c.root_ceiling(right**3/p)
        assert (error-overlap)**2 >= right**3/p
        floor = base+witness_quadratic(q,m,s,error)
        if floor >= best:
            continue
        if right-left <= step:
            best = floor
        else:
            middle = (left+right)/2
            pending.extend([(middle,right),(left,middle)])
    return Q(best*c.SCALE//1, c.SCALE)


@lru_cache(maxsize=32768)
def monotone_witness_direction(fl, D, price, overlap):
    s = c.checked_root_floor(fl)
    assert 0 < s <= 1 and 0 <= D < Q(2,5)
    p = 1-D
    q, m = c.OMEGA*p-price, c.GAMMA*p
    error = overlap+c.root_ceiling(D**3/p)
    # Select a feasible supporting slope. The derivative certificate below
    # works with any such slope.
    beta = m*error*s/(q+m*error**2+2*m*s**2)
    t = min(max(Q(0), s*(1-beta**2)-error*beta), q/(4*m*s))
    t = Q(t*c.SCALE//1,c.SCALE)
    linear = c.OMEGA-2*c.GAMMA*t*s
    denominator_min = linear*Q(3,5)-price
    upper_K = overlap+c.root_ceiling(Q(2,5)**3*Q(3,5))
    upper_K_prime = Q(5,4)
    assert upper_K_prime**2 >= Q(9,4)*Q(2,3)
    if denominator_min <= 0:
        return adaptive_witness_direction(fl,D,price,overlap)
    derivative_floor = (price-c.GAMMA*(2*t*s-t*t)
        -(c.GAMMA*t)**2*(2*upper_K*upper_K_prime/denominator_min
                        +upper_K**2*linear/denominator_min**2))
    if derivative_floor < 0:
        return adaptive_witness_direction(fl,D,price,overlap)
    floor = m*(2*t*s-t*t)-(m*t*error)**2/(q-2*m*t*s)
    return Q(max(Q(0),min(floor,price*(Q(2,5)-D)))*c.SCALE//1,c.SCALE)


@lru_cache(maxsize=32768)
def monotone_witness(fl, top, hi, D, edge, price, root_up):
    if fl == 0:
        return Q(0)
    assert 0 < price < c.OMEGA*edge and 0 < D < Q(1,5)
    assert 0 < fl < 1 and 0 <= top <= 2*hi
    overlap = root_up(Q(5,8)*top*(2*hi-top))
    assert overlap >= 0 and overlap**2 >= Q(5,8)*top*(2*hi-top)
    return (monotone_witness_direction(fl,D,price,Q(0))
            +monotone_witness_direction(fl,D,price,overlap))/2
