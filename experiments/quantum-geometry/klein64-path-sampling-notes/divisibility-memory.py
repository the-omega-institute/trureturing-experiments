"""Memory needed to report whether one of three labelled addresses is divisible by M.

Run with Python 3.10 or later:
python3 experiments/quantum-geometry/klein64-path-sampling-notes/divisibility-memory.py

States are the three residues ordered by current vertex offset. The program
checks reachability and pairwise distinguishability for small odd moduli,
the block identities used in the proof, the size of the large modulus, the
packing lower bounds and the table of 2^27 multipliers of the click reader.
"""

import sys
from fractions import Fraction
from itertools import product
from math import ceil, comb, exp, factorial, gcd, isqrt, log, pi, sin

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label, flush=True)
    if not condition:
        sys.exit(1)


def digit_step(x, b, m):
    if b == 0:
        return tuple((4 * v + 3) % m for v in x)
    return tuple((4 * x[(k - (b - 1)) % 3] + k) % m for k in range(3))


def frame(x, gate, m):
    for shift in (4, 2, 0):
        x = digit_step(x, (gate >> shift) & 3, m)
    return x


def invariant_set(m):
    g = gcd(m, 9)
    return {x for x in product(range(m), repeat=3) if (x[0] + 4 * x[1] + 7 * x[2] - 3) % g == 0}


def layers(m, depth):
    """Sets of states reached by all words of each length up to depth."""
    current = {(1, 1, 1)}
    out = [current]
    for _ in range(depth):
        current = {frame(x, g, m) for x in current for g in range(64)}
        out.append(current)
    return out


def minimal_classes(states, m):
    """Moore refinement for the output 'some coordinate is 0'."""
    block = {x: int(0 in x) for x in states}
    while True:
        signature = {x: (block[x],) + tuple(block[frame(x, g, m)] for g in range(64)) for x in states}
        names = {}
        new = {x: names.setdefault(signature[x], len(names)) for x in states}
        if len(set(new.values())) == len(set(block.values())):
            return len(set(new.values()))
        block = new


# 1. Reachable states and minimal automata for small odd moduli.
for m in (3, 5, 7, 9, 15):
    s = invariant_set(m)
    reached = layers(m, 6)
    closed = all(frame(x, g, m) in s for x in s for g in range(64))
    check(f"M = {m}: S has M^3/gcd(M,9) = {len(s)} states, is closed, and depth 6 reaches all of it",
          len(s) == m ** 3 // gcd(m, 9) and closed and reached[-1] == s)
    check(f"M = {m}: all {len(s)} states are pairwise distinguishable", minimal_classes(s, m) == len(s))

# 2. Block identities: with r = 3 ord_M(4) quarter steps, centres act as the identity
# and a final corner b acts as x -> R^(b-1) x + e with e = (-3, -2, -1).
for m in (5, 7, 9, 15, 25):
    order = next(k for k in range(1, m + 1) if pow(4, k, m) == 1)
    r = 3 * order
    ok = True
    for x in product(range(m), repeat=3):
        y = x
        for _ in range(r):
            y = digit_step(y, 0, m)
        ok &= y == x
        for b in (1, 2, 3):
            y = x
            for _ in range(r - 1):
                y = digit_step(y, 0, m)
            y = digit_step(y, b, m)
            ok &= y == tuple((x[(k - (b - 1)) % 3] + k - 3) % m for k in range(3))
    check(f"M = {m}: centre blocks fix every state, corner blocks rotate and add (-3,-2,-1)", ok)

rows = [(-3, -2, -1), (-1, -3, -2), (-2, -1, -3)]
det = (rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
       - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
       + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0]))
minor = rows[0][1] * rows[1][2] - rows[0][2] * rows[1][1]
check("e, Re, R^2 e have determinant -18, a 2x2 minor 1, and lie in the kernel mod 9",
      det == -18 and abs(minor) == 1 and all((a + 4 * b + 7 * c) % 9 == 0 for a, b, c in rows))

# 3. The large modulus.
Q = 106 * 31 ** 3
sieve = bytearray([1]) * (Q + 1)
sieve[0:2] = b"\x00\x00"
for p in range(2, isqrt(Q) + 1):
    if sieve[p]:
        sieve[p * p::p] = bytes(len(range(p * p, Q + 1, p)))
powers = []
for p in range(3, Q + 1, 2):
    if sieve[p]:
        q = p
        while q * p <= Q:
            q *= p
        powers.append(q)
while len(powers) > 1:
    powers = [powers[i] * powers[i + 1] if i + 1 < len(powers) else powers[i] for i in range(0, len(powers), 2)]
M = powers[0]
K = M ** 3 // 9
check(f"Q = {Q}: M has {M.bit_length()} bits, 9 | M, ceil(log2(M^3/9)) = {(K - 1).bit_length()}",
      M.bit_length() == 4555847 and M % 9 == 0 and (K - 1).bit_length() == 13667536)

# 4. Packing lower bounds with delta = 3/64.
log_k = (13667536 - 1) * log(2)
growth = log(1 + 2 / Fraction(3, 64))
mixed = ceil(((log_k / growth) + 1) ** 0.5)
pure = ceil(log_k / growth / 2)
check(f"mixed memory needs d >= {mixed} > 2^10, pure memory d >= {pure} > 2^20",
      mixed > 2 ** 10 and pure > 2 ** 20)

# 5. A table of N = 2^27 multipliers: failure bounds by the rank of the short relations.
def coefficient(k, h):
    """Fourier coefficient of sin(pi x)^(2k) at frequency h."""
    return Fraction((-1) ** (h % 2) * comb(2 * k, k + h), 4 ** k) if abs(h) <= k else Fraction(0)


def moment(k, v):
    """k-th moment of the click rate when the short relations are the multiples of v."""
    multiples = range(-k, k + 1) if any(v) else (0,)
    return sum((coefficient(k, m * v[0]) * coefficient(k, m * v[1]) * coefficient(k, m * v[2]) for m in multiples),
               Fraction(0))


def log_ratio_bounds(v, terms=24):
    """Rational bounds for ln v, v > 0, from the series of 2 artanh((v - 1)/(v + 1))."""
    t = (v - 1) / (v + 1)
    s = 2 * sum((t ** (2 * j + 1) / (2 * j + 1) for j in range(terms)), Fraction(0))
    tail = 2 * abs(t) ** (2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))
    return s - tail, s + tail


def divergence_lower(x, p):
    """Rational lower bound for the binary relative entropy KL(x || p)."""
    return x * log_ratio_bounds(x / p)[0] + (1 - x) * log_ratio_bounds((1 - x) / (1 - p))[0]


N, delta = 2 ** 27, Fraction(3, 64)
taylor = sum(((-2) ** k * moment(k, (0, 0, 0)) / factorial(k) for k in range(5)), Fraction(0))
rate0 = 1 - taylor - 2 * delta
check(f"rank 0: E exp(-2X) <= {taylor} and the rate {rate0} exceeds 0.077",
      taylor == Fraction(868649, 1048576) and rate0 == Fraction(81623, 1048576) and rate0 > Fraction(77, 1000))

table = {(0, 0, 0): ("1/8", "27/512"), (0, 1, 1): ("3/16", "105/1024"), (0, 1, 2): ("1/8", "21/512"),
         (1, 1, 1): ("3/32", "45/2048"), (1, 1, 2): ("1/8", "31/512"), (1, 2, 2): ("1/8", "13/256")}
primitive = {tuple(sorted(map(abs, v))) for v in product(range(-2, 3), repeat=3)
             if gcd(*v) == 1 and sum(c != 0 for c in v) > 1}
rates = {v: (moment(1, v) - delta) ** 2 / (2 * moment(2, v)) for v in table}
check("rank 1: the five primitive relations and the six pairs (mu, nu) are as listed; the least rate is 1/20",
      primitive == set(table) - {(0, 0, 0)}
      and all((moment(1, v), moment(2, v)) == tuple(map(Fraction, pair)) for v, pair in table.items())
      and min(rates.values()) == Fraction(1, 20) == rates[(1, 1, 1)])

box = [w for w in product(range(-4, 5), repeat=3) if any(w)]


def sample_triple(v, m):
    """A nonzero triple whose short relations are exactly the multiples of v in [-4, 4]^3."""
    wanted = {w for w in box if any(w == tuple(q * c for c in v) for q in range(-4, 5))}
    for z in product((1, 5, 23, 101), range(1, m), range(1, m, 97)):
        if (v[0] * z[0] + v[1] * z[1] + v[2] * z[2]) % m == 0 \
                and {w for w in box if (w[0] * z[0] + w[1] * z[1] + w[2] * z[2]) % m == 0} == wanted:
            return z
    return None


m, ok = 1009, True
for v in table:
    z = sample_triple(v, m)
    ok &= z is not None
    clicks = [(sin(pi * a * z[0] / m) * sin(pi * a * z[1] / m) * sin(pi * a * z[2] / m)) ** 2 for a in range(m)]
    ok &= abs(sum(clicks) / m - moment(1, v)) < 1e-12 and abs(sum(c * c for c in clicks) / m - moment(2, v)) < 1e-12
check(f"rank 0 and 1: direct averages modulo {m} agree with (mu, nu) for one triple of each kind", ok)

grid = 180
check("three-term relation: (sin A sin B sin(A + B))^2 <= 27/64 on a grid of angles",
      max((sin(pi * a / grid) * sin(pi * b / grid) * sin(pi * (a + b) / grid)) ** 2
          for a in range(grid) for b in range(grid)) <= 27 / 64 + 1e-12)

kl0, kl1 = divergence_lower(delta, Fraction(1, 8)), divergence_lower(Fraction(1, 9), Fraction(2, 9))
check(f"rank 2 and 3: KL(3/64 || 1/8) > {float(kl0):.6f} > 0.0355 and KL(1/9 || 2/9) > {float(kl1):.6f} > 0.0416",
      kl0 > Fraction(355, 10000) and kl1 > Fraction(416, 10000))

log_m = Fraction(4555847 * 7, 10)
tail = [3 * log_m - Fraction(77, 1000) * N,
        2 * log_m - Fraction(1, 20) * N + log(4 * 728),
        log_m - Fraction(35, 1000) * N + 2 * log(728 * 32)]
check("the failure probabilities of all triples sum to less than 1 for N = 2^27",
      log_ratio_bounds(Fraction(2))[1] < Fraction(7, 10) and log_m < Fraction(24, 1000) * N
      and sum(exp(float(x)) for x in tail) < 1)

# 6. The average click rate (1 + N2/2 - N3/4)/8 of the shared multiplier.
for m in (7, 9):
    worst, ok = 1.0, True
    for z in product(range(1, m), repeat=3):
        avg = sum(sin(pi * a * z[0] / m) ** 2 * sin(pi * a * z[1] / m) ** 2 * sin(pi * a * z[2] / m) ** 2
                  for a in range(m)) / m
        n2 = sum((z[i] - z[j]) % m == 0 or (z[i] + z[j]) % m == 0 for i, j in ((0, 1), (0, 2), (1, 2)))
        n3 = sum((z[0] + s1 * z[1] + s2 * z[2]) % m == 0 for s1 in (1, -1) for s2 in (1, -1))
        ok &= abs(avg - (1 + n2 / 2 - n3 / 4) / 8) < 1e-12
        worst = min(worst, avg)
    check(f"M = {m}: average click rate formula holds on all nonzero triples, minimum {worst:.6f} = 3/32",
          ok and abs(worst - 3 / 32) < 1e-12)

print(f"PASS {CHECKS} checks")
