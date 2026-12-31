"""Exact guarded stationary matching and Fourier exclusion at cap 41."""

from fractions import Fraction as Q
from math import factorial, gcd, isqrt
from itertools import product

# Outward rational intervals with fixed denominators.
GRID=10**26
def floor(x):
    return Q(x.numerator*GRID//x.denominator, GRID)
def ceil(x):
    return -floor(-x)
class I:
    def __init__(self,lo,hi=None):
        self.lo=floor(Q(lo));self.hi=ceil(Q(lo if hi is None else hi))
        assert self.lo<=self.hi
    def __add__(self,o):
        o=box(o)
        return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __sub__(self,o):
        return self+-box(o)
    def __rsub__(self,o):
        return box(o)+-self
    def __mul__(self,o):
        o=box(o); values=[a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)]
        return I(min(values),max(values))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=box(o);assert not o.lo<=0<=o.hi
        return self*I(1/o.hi,1/o.lo)
    def __rtruediv__(self,o):
        return box(o)/self
def box(x):
    return x if isinstance(x,I) else I(x)

def atan_inv(n):
    x=Q(1,n)
    total=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(25))
    return I(total-x**51/51,total)

def log_unit(x):
    t=(x-1)/(x+1)
    assert 0<=t<=Q(1,3)
    y=sum(2*t**(2*k+1)/(2*k+1) for k in range(32))
    return I(y,y+2*t**65/(65*(1-t*t)))
LN2=log_unit(Q(2))
def log_point(x):
    assert x>0
    e=0
    while x<1:
        x*=2;e-=1
    while x>=2:
        x/=2;e+=1
    return log_unit(x)+e*LN2
def log(x):
    return I(log_point(x.lo).lo,log_point(x.hi).hi)
def exp_point(x):
    assert abs(x)<=Q(1,2)
    s=sum(x**k/factorial(k) for k in range(20))
    err=2*abs(x)**20/factorial(20)
    return I(s-err,s+err)
def exp(x):
    return I(exp_point(x.lo).lo,exp_point(x.hi).hi)
PI=16*atan_inv(5)-4*atan_inv(239)
N=1024
H=sum(Q(1,n) for n in range(1,N+1))
A=H-log(I(N))-Q(1,2*N)
GAMMA=A+I(0,Q(1,N*N))
M=2+GAMMA-log(4*PI)
assert M.lo>Q(1,25)

P=41
RADIUS = Q(1, 10**10)
SPECS_21 = (
    ('triangle', (20, 1, 20)),
    ('triangle', (19, 2, 19)),
    ('triangle', (18, 1, 21)),
    ('triangle', (2, 1, 16)),
    ('triangle', (9, 1, 9)),
    ('triangle', (6, 3, 6)),
    ('triangle', (3, 2, 4)),
    ('binary', (20, 3, 10)),
    ('binary', (37, 6, 18)),
    ('binary', (6, 1, 3)),
    ('binary', (39, 8, 12)),
    ('triangle', (2, 1, 2)),
    ('binary', (33, 10, 15)),
    ('binary', (36, 11, 18)),
    ('triangle', (1, 1, 2)),
    ('binary', (17, 6, 7)),
    ('binary', (31, 11, 14)),
    ('binary', (5, 2, 2)),
    ('binary', (20, 9, 10)),
    ('binary', (31, 14, 15)),
    ('binary', (2, 1, 1)),
)

SPECS_22_MIDDLE = (
    ('gate-word',
     ((0, -2, -2, -3),
      (1, 0, 36, 0, 47, 0, 9, 4, 0, 39, 0, 41, 0, 12, 7, 0, 33, 0, 44, 15, 0, 1, 0, 36, 47, 0,
       9, 0, 4, 39, 0, 41, 0, 12, 7, 0, 33, 0, 44, 0, 15))),
    ('gate-word',
     ((-1, 1, 4, 3),
      (33, 59, 45, 19, 3, 64, 5, 0, 37, 27, 61, 3, 64, 22, 33, 59, 8, 61, 3, 64, 5, 59, 45,
       19, 0, 3, 64, 5, 59, 8, 61, 48, 21, 0, 5, 59, 45, 19, 48, 36, 64))),
    ('gate-word',
     ((-5, -2, -12, -1), (59, 8, 36, 21, 49, 15, 22, 52, 63, 63, 55, 42, 53, 54, 60, 31))),
    ('gate-word', ((-7, 17, 33, 1), (0, 0, 22, 54, 46, 14, 52, 0, 0, 43, 11, 12, 14, 52))),
    ('gate-word', ((4, 8, -11, -1), (18, 7, 23, 31, 47, 8, 10, 31, 49))),
    ('gate-word',
     ((1, 1, 1, 0), (6, 35, 33, 12, 5, 8, 0, 3, 38, 13, 0, 3, 38, 6, 35, 33, 48))),
    ('gate-word',
     ((-9, -1, -8, -6),
      (21, 2, 39, 23, 45, 28, 47, 14, 10, 32, 29, 18, 10, 3, 63, 39, 46, 40, 38, 43, 48, 56,
       10, 31, 37, 14, 3, 38, 16, 35, 19, 38))),
    ('gate-word',
     ((2, -5, -5, -13),
      (3, 27, 43, 3, 4, 28, 44, 4, 28, 44, 4, 59, 60, 3, 27, 43, 3, 27, 43))),
    ('gate-word', ((0, 1, 0, 0), (0, 1, 0, 10))),
    ('gate-word', ((0, 1, 1, 0), (0, 1, 7, 0, 46))),
    ('gate-word',
     ((0, 1, 0, 0),
      (0, 1, 0, 10, 1, 0, 10, 0, 1, 0, 10, 1, 0, 10, 0, 1, 0, 10, 1, 0, 10, 1, 0, 10, 0, 1, 0,
       10, 1, 0, 10, 0, 1, 0, 10, 1, 0, 10, 0, 1, 10))),
    ('gate-word', ((0, 1, 0, 0), (0, 1, 0, 10, 1, 0, 10, 0, 1, 0, 10, 1, 0, 10, 0, 1, 10))),
    ('gate-word', ((0, 1, 1, 0), (1, 7, 0, 46))),
    ('gate-word',
     ((1, 1, 1, 0),
      (36, 39, 11, 35, 12, 15, 19, 11, 20, 40, 15, 19, 36, 20, 40, 35, 12, 36, 16, 23, 35, 12,
       24, 39, 11, 20, 23, 35, 19, 36, 16, 23, 15, 19))),
    ('gate-word',
     ((0, 1, 0, 0),
      (0, 1, 10, 1, 0, 10, 1, 10, 1, 0, 10, 1, 0, 10, 1, 10, 1, 0, 10, 1, 10, 0, 1, 10, 1, 0,
       10, 1, 10, 1, 0, 10, 1, 10))),
    ('gate-word',
     ((0, 1, 0, 0),
      (0, 1, 10, 1, 0, 10, 1, 10, 0, 1, 10, 1, 0, 10, 1, 10, 1, 0, 10, 1, 10, 0, 1, 10, 1, 0,
       10, 1, 10, 0, 1, 10, 1, 10))),
    ('gate-word', ((0, 1, 0, 0), (0, 1, 10, 1, 0, 10, 1, 10, 1, 0, 10, 1, 10))),
    ('gate-word', ((0, 1, 1, 0), (1, 7, 46))),
    ('gate-word', ((0, 1, 0, 0), (1, 0, 10, 1, 10, 1, 10))),
    ('gate-word',
     ((0, 1, 0, 0),
      (0, 1, 10, 1, 10, 1, 10, 0, 1, 10, 1, 10, 1, 10, 1, 0, 10, 1, 10, 1, 10, 1, 0, 10, 1,
       10, 1, 10, 1, 0, 10, 1, 10, 1, 10, 1, 10))),
    ('gate-word',
     ((0, 1, 0, 0),
      (1, 0, 10, 1, 10, 1, 10, 1, 10, 1, 10, 1, 10, 1, 10, 1, 10, 1, 10, 1, 10, 1, 10))),
    ('gate-word',
     ((1, 1, 1, 0),
      (15, 21, 5, 22, 21, 14, 7, 22, 32, 7, 29, 6, 32, 15, 6, 23, 13, 15, 5, 13, 22, 32, 13,
       8, 21, 32))),
)

SPECS_22 = (
    ('reversal', (2, 7, (3, 6, 2, 3, 4, 7, 6, 2, 3, 5))),
    ('reversal', (1, 8, (6, 4, 3, 1, 2, 5, 5, 1, 4, 1, 2, 2, 2, 3))),
    ('reversal', (2, 5, (2, 1, 1, 3, 1, 1))),
    ('reversal', (4, 9, (2, 1, 1, 1, 2, 3, 1, 1, 1, 2))),
    ('triangle', (19, 3, 19)),
    ('triangle', (20, 1, 20)),
    ('binary', (29, 2, 14)),
    ('triangle', (7, 1, 7)),
    ('binary', (35, 4, 17)),
    ('triangle', (4, 1, 4)),
    ('binary', (19, 3, 9)),
    ('binary', (25, 4, 12)),
    ('binary', (19, 4, 8)),
    ('binary', (4, 1, 2)),
    ('binary', (39, 10, 14)),
    ('binary', (23, 6, 6)),
    ('binary', (27, 8, 13)),
    ('binary', (21, 8, 8)),
    ('binary', (13, 5, 6)),
    ('binary', (7, 3, 3)),
    ('binary', (37, 16, 18)),
    ('binary', (21, 10, 10)),
)

REVERSAL_PAYLOADS = (
    (6, 0, -4, -4), (7, 1, -3, -3), (7, 3, -1, -3), (7, 3, 1, -3),
    (7, 3, 3, -1), (6, 4, 4, 0), (4, 4, 6, 0), (3, 3, 7, 1),
    (1, 3, 7, 3), (-1, 3, 7, 3),
)


def word(spec):
    kind, parameters = spec
    if kind == "gate-word":
        seed, letters = parameters
        assert gcd(*seed) == 1
        start = tuple(2 * coordinate for coordinate in seed)
        current = start
        payloads = []
        for index in letters:
            assert 0 <= index < len(LETTERS)
            payloads.append(current)
            image = apply(LETTERS[index], current)
            assert all(value.denominator == 1 for value in image)
            current = tuple(int(value) for value in image)
        assert current == start
        return payloads
    if kind == "triangle":
        labels = ((0, 1, 1, 0), (0, 0, 1, 1), (0, -1, 0, 1))
        return [label for label, count in zip(labels, parameters) for _ in range(count)]
    if kind == "reversal":
        first, last, durations = parameters
        forward = REVERSAL_PAYLOADS[first:last + 1]
        labels = forward + forward[-2:0:-1]
        assert len(labels) == len(durations)
        return [label for label, count in zip(labels, durations) for _ in range(count)]
    assert kind == "binary"
    period, step, width = parameters
    labels = ((0, 1, 0, 0), (0, 0, 1, 0))
    return [labels[int((j * step) % period >= width)] for j in range(period)]

def atom(spec,l):
    w=word(spec)
    p=len(w)
    norm = sum(x*x for x in w[0])
    assert all(sum(x*x for x in state) == norm for state in w)
    distance = sum(sum((a-b)**2 for a, b in zip(w[j], w[(j+l) % p])) for j in range(p))
    return Q(distance, 2*p*norm)
def rhs(l, spacing):
    t = l * spacing
    q=exp(-t)
    ep=exp(t/2)
    em=exp(-t/2)
    trivial=1-(1+1/q)*log(1+q)/2+(1/q-1)*log(1-q)/2
    return (2-log(4*PI)-ep*(1-t)+em*(log(2*PI)-trivial)+GAMMA*(1-ep))/spacing
def inverse(rows):
    n=len(rows)
    a=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(rows)]
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j])
        a[j],a[k]=a[k],a[j]
        v=a[j][j]
        a[j]=[e/v for e in a[j]]
        for i in range(n):
            if i!=j:
                t=a[i][j]
                a[i]=[x-t*y for x,y in zip(a[i],a[j])]
    return [row[n:] for row in a]
def check_mixture(specs, spacing, minimum_weight, max_mass):
    lags = range(1, len(specs) + 1)
    matrix = [[atom(spec, l) for spec in specs] for l in lags]
    inv = inverse(matrix)
    target = [rhs(l, spacing) for l in lags]
    weights = [sum((v*c for v, c in zip(row, target)), I(0)) for row in inv]
    assert all(weight.lo > minimum_weight for weight in weights)
    mass = sum(weights, I(0)) * spacing / M
    assert mass.hi < max_mass
    return float(min(weight.lo for weight in weights)), float(mass.hi)

def multiply(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a * e - b * f - c * g - d * h,
            a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f,
            a * h + b * g - c * f + d * e)

def gate(left_signs, right_signs):
    left = (Q(1, 2), *(Q(sign, 2) for sign in left_signs))
    right_bar = (Q(1, 2), *(-Q(sign, 2) for sign in right_signs))
    columns = []
    for i in range(4):
        basis = tuple(int(i == j) for j in range(4))
        columns.append(multiply(multiply(left, basis), right_bar))
    return tuple(zip(*columns))


def apply(matrix, payload):
    return tuple(sum(a * b for a, b in zip(row, payload)) for row in matrix)

def tags():
    for candidate in range(3, 100_000, 2):
        if all(candidate % divisor for divisor in range(3, isqrt(candidate) + 1, 2)):
            yield candidate

ID = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
SIGNS = tuple(product((1, -1), repeat=3))
LETTERS = (ID, *(gate(a, b) for a, b in product(SIGNS, repeat=2)))

def compile_and_replay(specs):
    primes = tags()
    states, rows, intended = [], [], []
    for spec in specs:
        payloads = word(spec)
        period = len(payloads)
        assert 2 <= period <= P
        phase_tags = [next(primes) for _ in payloads]
        first_index = len(states)
        for phase, source in enumerate(payloads):
            nxt = (phase + 1) % period
            target = payloads[nxt]
            letter = next(letter for letter in LETTERS if apply(letter, source) == target)
            tag = phase_tags[phase]
            states.append(tuple(tag * value for value in source))
            rows.append((phase_tags[nxt], tag, letter))
            intended.append(first_index + nxt)
    assert len(set(states)) == len(states)
    rows = [(num, 2*den, tuple(tuple(int(2*v) for v in row) for row in letter))
            for num, den, letter in rows]
    rows.append((1, 1, ID))
    states.append((1, 0, 0, 0))
    intended.append(len(states) - 1)
    for i, state in enumerate(states):
        designated = False
        for j, (numerator, denominator, gate) in enumerate(rows):
            image = tuple(numerator * value for value in apply(gate, state))
            if any(value % denominator for value in image):
                continue
            assert j == i or j == len(rows) - 1
            if j == i:
                assert tuple(value // denominator for value in image) == states[intended[i]]
                designated = True
        assert designated
    return len(states)

SEPARATOR_23 = (
    -529361, 20289, 65031, 43951, 136221, 318661, 345299, 227034,
    232328, 276312, 258703, 264970, 239730, 181911, 244813, 300714,
    162993, 17378, -36494, -35861, -119262, -591440, -1000000,
)

SEPARATOR_23_WIDER = (
    -177700, 35796, 118721, -2255, 128801, 95983, 126506, 232122,
    258758, 206399, 229677, 226519, 175479, 211664, 202615, 65244,
    18717, 74652, -61254, 48422, -20314, -237610, -1000000,
)

def cos_at_root(h, p):
    residue = h % p
    factor = Q(2 * min(residue, p - residue), p)
    angle = factor * (PI.lo + PI.hi) / 2
    center = sum((-1)**j * angle**(2*j) / factorial(2*j) for j in range(25))
    error = angle**50 / factorial(50) + factor * (PI.hi - PI.lo) / 2
    return I(center - error, center + error)

def check_separator(separator, spacing, gap):
    nonzero_roots = 0
    for p in range(2, P+1):
        for h in range(1, p//2+1):
            if gcd(h, p) != 1:
                continue
            value = sum((coefficient * (1 - cos_at_root(l*h, p))
                         for l, coefficient in enumerate(separator, 1)), I(0))
            assert value.lo > Q(1, 2)
            nonzero_roots += 1
    target = sum((coefficient * rhs(l, spacing)
                  for l, coefficient in enumerate(separator, 1)), I(0))
    assert target.hi < -gap
    return nonzero_roots

for center, specs, min_weight, max_mass, separator, gap in (
    (Q(1, 400), SPECS_21, Q(1, 50), Q(3, 50), SEPARATOR_23, 2_000_000),
    (Q(1, 400), SPECS_22_MIDDLE, Q(9, 2000), Q(21, 500), SEPARATOR_23, 2_000_000),
    (Q(3, 500), SPECS_22, Q(1, 100), Q(1, 3), SEPARATOR_23_WIDER, 60_000),
):
    spacing = I(center - RADIUS, center + RADIUS) / P
    weight, mass = check_mixture(specs, spacing, min_weight, max_mass)
    states = compile_and_replay(specs)
    roots = check_separator(separator, spacing, gap)
    print(f"T = {center} +/- {RADIUS}: {states-1} tagged states plus one constant.")
    print(f"Matching through {len(specs)} lags; scaled weights > {weight:.8f}, "
          f"nonconstant probability < {mass:.8f} (rounded diagnostics).")
    print(f"Exclusion at lag {len(separator)}: all {roots} nonzero roots pass, "
          f"scaled arithmetic value < -{gap:,}.")
