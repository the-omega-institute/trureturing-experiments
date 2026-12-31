"""Exact stationary cutoff on 23 stations at cap 41 near span 10^-8."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd, isqrt

P = 41
SPAN = Q(1, 10**8)
RADIUS = Q(1, 10**10)
DELTA_LO = (SPAN - RADIUS) / P
DELTA_HI = (SPAN + RADIUS) / P
GRID = 10**19
SEPARATOR = (
    -1000000, -45028, 134563, 238671, 294943, 330982,
    403833, 387791, 272957, 295160, 312272, 287410, 330707,
    406207, 317445, 253467, 227783, 139116, -10989,
    -355735, -1000000, -1000000,
)

# Gate 0 is identity. Gate 1+8a+b uses the sign triples a,b in order (+++ ... ---).
ATOMS = (
    ((0, -2, -2, -3), (1, 0, 36, 0, 47, 0, 9, 4, 0, 39, 0, 41, 0, 12, 7, 0, 33, 0, 44, 15, 0, 1, 0, 36, 47, 0, 9, 0, 4, 39, 0, 41, 0, 12, 7, 0, 33, 0, 44, 0, 15)),
    ((-1, 1, 4, 3), (33, 59, 45, 19, 3, 64, 5, 0, 37, 27, 61, 3, 64, 22, 33, 59, 8, 61, 3, 64, 5, 59, 45, 19, 0, 3, 64, 5, 59, 8, 61, 48, 21, 0, 5, 59, 45, 19, 48, 36, 64)),
    ((-9, 9, 8, 3), (30, 64, 35, 11, 34, 46, 28, 18, 1, 47, 44, 31, 19, 10, 30, 64, 35, 11, 34, 46, 28, 18, 1, 47, 44, 31, 19, 10)),
    ((-6, 6, -5, -5), (62, 55, 2, 34, 13, 11, 24, 9, 55, 32, 34, 13, 28, 41, 62, 0, 2, 61, 13, 41, 54, 9, 28, 53, 4, 13, 37, 11)),
    ((-2, -7, -7, 4), (44, 38, 32, 61, 4, 4, 30, 44, 38, 32, 61, 4, 4, 30)),
    ((1, 1, 1, 0), (40, 35, 33, 12, 5, 8, 4, 3, 38, 13, 4, 3, 38, 40, 35, 33, 48)),
    ((-1, 0, 8, 3), (52, 55, 7, 22, 45, 61, 44, 60, 45, 61, 44, 60, 45, 51, 23, 48, 22, 6, 61, 62, 5, 6, 61, 62, 5)),
    ((-3, -2, 10, 5), (0, 34, 40, 37, 33, 52, 42, 37, 0, 0, 56, 48, 0, 0, 56, 39, 50)),
    ((1, 6, 2, -4), (30, 46, 6, 8, 32, 48, 8, 32, 63, 57, 62, 48, 8, 62, 64, 47, 41, 46, 47, 41, 31, 47, 7, 46, 6, 30, 46, 6, 30, 46, 6)),
    ((-16, 5, -2, 9), (40, 34, 35, 40, 34, 35)),
    ((1, -9, 11, -12), (0, 19, 56, 31, 15, 7, 5, 54, 16, 44, 63, 62, 49, 50, 53, 51, 58, 22, 23, 59, 12, 36, 25, 25, 22)),
    ((2, 3, 5, 8), (47, 8, 54, 45, 7, 56, 46, 47, 14, 7, 56, 46, 5, 55, 48, 6, 53, 47, 8, 54, 45, 7, 56, 46, 5, 55, 48, 6, 53)),
    ((0, 1, 1, 0), (38, 50, 52, 46, 52, 25, 64, 60, 13, 6, 45, 9, 57, 34, 19, 13, 60, 25, 14, 59, 38, 57, 50, 31, 61, 56, 25, 64, 17, 25, 16, 29, 48)),
    ((4, 3, 4, 5), (58, 18, 58, 52, 28, 52, 19, 27, 23, 27, 23, 27, 26, 50, 52, 19, 18, 28, 25)),
    ((4, -4, -3, -11), (9, 33, 4, 44, 4, 44, 4, 44, 4, 44, 38, 14, 41, 1, 41, 1, 41, 36, 12, 36, 2, 1, 6)),
    ((7, 3, -3, -1), (31, 59, 31, 64, 31, 31, 44, 21, 31, 31, 54, 31, 21, 31, 1, 31, 31, 21, 31, 1, 31, 31, 21, 31, 1, 31, 11, 31, 44, 31, 31, 11, 31, 59, 17, 64, 3)),
    ((5, 1, 0, 0), (30, 26, 22, 18, 54, 50, 62, 58, 30, 26, 22, 18, 21, 61, 26, 22, 18, 54, 50, 62, 58, 50, 54, 22, 18, 54, 50, 62, 58)),
    ((1, 0, 0, 0), (29, 29, 29, 17, 29, 29, 29, 29, 29, 62, 29, 29, 29)),
    ((3, 0, -2, -2), (11, 58, 41, 24, 41, 58, 37, 28, 58, 11, 54)),
    ((5, 1, 0, 0), (43, 5, 60, 5, 15, 50, 15, 33, 24, 41, 24, 43, 22, 43, 5, 15, 50, 15, 33, 32, 33, 7, 43, 22, 43, 5, 60, 5, 15, 33, 32, 33, 24, 58, 24)),
    ((3, 4, 4, 5), (59, 43, 57, 51, 49, 57, 51, 42, 57, 57, 57, 57, 57, 57, 57, 43, 26, 57, 57, 57)),
)

def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(c, a):
    x, y = c * a[0], c * a[1]
    return min(x, y), max(x, y)


def rounded(a):
    return Q((a[0] * GRID).__floor__(), GRID), Q((a[1] * GRID).__ceil__(), GRID)


def atan_inverse(n):
    x = Q(1, n)
    value = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(25))
    return value - x**51 / 51, value


def log_unit(x):
    y = (x - 1) / (x + 1)
    assert 0 <= y <= Q(1, 3)
    value = sum(2*y**(2*j+1) / (2*j+1) for j in range(32))
    return value, value + 2*y**65 / (65*(1-y*y))


LOG_TWO = log_unit(Q(2))


def log_positive(x):
    x = Q(x)
    exponent = 0
    assert x >= 1
    while x >= 2:
        exponent += 1
        x /= 2
    return rounded(add(scale(exponent, LOG_TWO), log_unit(x)))


PI = rounded(add(scale(16, atan_inverse(5)), scale(-4, atan_inverse(239))))
n = 1024
harmonic = sum(Q(1, j) for j in range(1, n+1))
ln_n = log_positive(n)
gamma = rounded((
    harmonic - ln_n[1] - Q(1, 2*n),
    harmonic - ln_n[0] - Q(1, 2*n) + Q(1, n*n),
))
cusp = (
    (gamma[0] - 1 + log_positive(2*PI[0])[0]) / 2,
    (gamma[1] - 1 + log_positive(2*PI[1])[1]) / 2,
)
mass_lower = 2 + gamma[0] - log_positive(4*PI[1])[1]
assert mass_lower > Q(1, 25)
common = rounded((
    log_positive(1/DELTA_HI)[0]/2 - cusp[1],
    log_positive(1/DELTA_LO)[1]/2 - cusp[0],
))
log_lag = [log_positive(j) for j in range(1, len(SEPARATOR)+1)]


def target_linear(coefficients):
    # Scaled loss b_j = j*(common - log(j)/2), with error at most 2*j*j*DELTA_HI.
    affine = sum(w*j for j, w in enumerate(coefficients, 1))
    error = 2*DELTA_HI*sum(abs(w)*j*j for j, w in enumerate(coefficients, 1))
    result = scale(affine, common)
    for j, w in enumerate(coefficients, 1):
        result = add(result, scale(-Q(w)*j/2, log_lag[j-1]))
    return result[0]-error, result[1]+error


def qmul(a, b):
    p, q, r, s = a
    v, w, x, y = b
    return (
        p*v-q*w-r*x-s*y,
        p*w+q*v+r*y-s*x,
        p*x-q*y+r*v+s*w,
        p*y+q*x-r*w+s*v,
    )


def gate(left, right):
    # Return twice the normalized gate matrix.
    a = (1, *left)
    b = (1, *(-sign for sign in right))
    cols = [qmul(qmul(a, tuple(int(i == j) for i in range(4))), b) for j in range(4)]
    assert all(entry % 2 == 0 for col in cols for entry in col)
    return tuple(tuple(entry//2 for entry in row) for row in zip(*cols))


IDENTITY = tuple(tuple(2*int(i == j) for j in range(4)) for i in range(4))
signs = tuple(product((1, -1), repeat=3))
GATES = (IDENTITY, *(gate(a, b) for a, b in product(signs, repeat=2)))
assert len(set(GATES)) == 65


def apply(matrix, v):
    return tuple(sum(a*b for a, b in zip(row, v)) for row in matrix)


def payloads(seed, letters):
    assert gcd(*seed) == 1
    start = tuple(2*value for value in seed)
    current = start
    cycle = []
    for letter in letters:
        cycle.append(current)
        scaled = apply(GATES[letter], current)
        assert all(c % 2 == 0 for c in scaled)
        current = tuple(c//2 for c in scaled)
    assert current == start
    return cycle


def column(cycle, lag):
    p = len(cycle)
    norm = sum(v*v for v in cycle[0])
    assert all(sum(v*v for v in x) == norm for x in cycle)
    loss = sum(sum((a-b)**2 for a,b in zip(x, cycle[(j+lag) % p]))
               for j,x in enumerate(cycle))
    return Q(loss, 2*p*norm)


def inverse(rows):
    n = len(rows)
    matrix = [list(row)+[Q(i == j) for j in range(n)] for i,row in enumerate(rows)]
    for j in range(n):
        k = next(k for k in range(j,n) if matrix[k][j])
        matrix[j], matrix[k] = matrix[k], matrix[j]
        pivot = matrix[j][j]
        matrix[j] = [x/pivot for x in matrix[j]]
        for i in range(n):
            if i == j:
                continue
            ratio = matrix[i][j]
            matrix[i] = [x-ratio*y for x,y in zip(matrix[i],matrix[j])]
    return [row[n:] for row in matrix]


def address_primes():
    candidate = 3
    while True:
        if all(candidate % d for d in range(3, isqrt(candidate)+1, 2)):
            yield candidate
        candidate += 2


def check_one_table(cycles):
    primes = address_primes()
    rows, states = [], []
    for cycle, (_, letters) in zip(cycles, ATOMS):
        p = len(cycle)
        assert 2 <= p <= P
        tags = [next(primes) for _ in range(p)]
        offset = len(states)
        for j, v in enumerate(cycle):
            nxt = (j+1) % p
            states.append(tuple(tags[j]*x for x in v))
            rows.append((tags[nxt], 2*tags[j], GATES[letters[j]], offset+nxt))
    constant_index = len(states)
    states.append((1, 0, 0, 0))
    rows.append((1, 2, IDENTITY, constant_index))
    assert len(states) == len(set(states))
    for i, x in enumerate(states):
        good = []
        for j, (num, den, matrix, nxt) in enumerate(rows):
            image = tuple(num*c for c in apply(matrix, x))
            if any(c % den for c in image):
                continue
            good.append(j)
            if j == i:
                assert tuple(c//den for c in image) == states[nxt]
        expected = [i, constant_index] if i != constant_index else [constant_index]
        assert good == expected
    return constant_index


def cos_pair(x):
    x = min(x, 1-x)
    center = x*(PI[0]+PI[1])
    value = sum((-1)**j*center**(2*j)/factorial(2*j) for j in range(25))
    error = center**50/factorial(50) + x*(PI[1]-PI[0])
    return rounded((value-error, value+error))


def check_separator():
    roots = {Q(0): (Q(1), Q(1))}
    for p in range(2,P+1):
        for h in range(1,p//2+1):
            if gcd(h,p) == 1:
                roots[Q(h,p)] = cos_pair(Q(h,p))
    for phase in roots:
        if not phase:
            continue
        value = Q(0)
        for lag, weight in enumerate(SEPARATOR, 1):
            x = lag*phase % 1
            lo, hi = roots[min(x, 1-x)]
            value += weight * (1 - (hi if weight > 0 else lo))
        assert value > Q(1, 2)
    target_gap = target_linear(tuple(map(Q, SEPARATOR)))[1]
    assert target_gap < -14_000_000
    return len(roots)-1, target_gap


cycles = [payloads(seed, letters) for seed, letters in ATOMS]
matrix = [[column(cycle, lag) for cycle in cycles] for lag in range(1, len(ATOMS)+1)]
inverse_matrix = inverse(matrix)
weights = [target_linear(row) for row in inverse_matrix]
assert all(lo > Q(1, 25) for lo, hi in weights)
nonconstant = DELTA_HI * sum(hi for lo, hi in weights) / mass_lower
print('21 positive scaled weights > 1/25; nonconstant mass < 10^-6')
assert nonconstant < Q(1, 10**6)
print(check_one_table(cycles), 'private tags, one constant, every scaled-output check passed')
roots, _ = check_separator()
print(roots, 'nonzero Fourier pairs checked; scaled target pairing below -14,000,000')
print('Exact matching through lag 21. Universal stationary exclusion at lag 22.')
