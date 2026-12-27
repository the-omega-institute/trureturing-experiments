"""Robin's inequality on the zero-padded rays of periodic blueprint words.

Run with Python 3.10 or later:
python3 experiments/quantum-geometry/klein64-path-sampling-notes/blueprint-period-rays.py

A blueprint word of h frames is repeated from the sentinel 1 with vertex
offset 0. The program checks the divisibility facts of the note for h <= 5:
the factorizations of 64^h + 1 and 64^(3h) + 1, and, for h = 4 and 5, that
no address of a word whose pass moves the offset is divisible by S_h. The
last check uses a meet-in-the-middle count that is compared with direct
enumeration for h = 2 and 3. It also checks the numerical inequalities of
the comparison lemma with exact rationals.
"""

import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, log

CHECKS = 0
LIMIT = 300000


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label, flush=True)
    if not condition:
        sys.exit(1)


def gate_tables():
    """Arithmetic gate of each blueprint gate at each start offset, and its offset shift."""
    value = [[0] * 3 for _ in range(64)]
    shift = [0] * 64
    for gate in range(64):
        for start in range(3):
            offset, out = start, 0
            for position in (4, 2, 0):
                branch = (gate >> position) & 3
                if branch == 0:
                    digit = 3
                else:
                    offset = (offset + branch - 1) % 3
                    digit = offset
                out = 4 * out + digit
            value[gate][start] = out
            shift[gate] = (offset - start) % 3
    return value, shift


VALUE, SHIFT = gate_tables()


def word_shift(word):
    return sum(SHIFT[g] for g in word) % 3


def period(word):
    """Arithmetic gates from offset 0 until the offset returns to 0."""
    gates, offset = [], 0
    for _ in range(3):
        for g in word:
            gates.append(VALUE[g][offset])
            offset = (offset + SHIFT[g]) % 3
        if offset == 0:
            return gates
    raise AssertionError("offset did not return to 0")


def factor(n):
    out, p = {}, 2
    while p * p <= n and p <= LIMIT:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def is_prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n) + 1))


def direct_hits(h, modulus):
    """Hits of (word, phase, parity) by full enumeration, keyed by (phase, parity)."""
    hits, words = Counter(), 0
    for word in product(range(64), repeat=h):
        if word_shift(word) == 0:
            continue
        words += 1
        gates = period(word)
        d = len(gates)
        for r in range(d):
            low = 0
            for g in gates[:r]:
                low = 64 * low + g
            up = 0
            for g in gates[r:]:
                up = 64 * up + g
            if (64 ** r + low) % modulus == 0:
                hits[r, 0] += 1
            if (up - 1) % modulus == 0:
                hits[r, 1] += 1
    return words, hits


def parts(segment, offsets, positions, d, modulus):
    """Contributions of one half word to L(r) and U(r) modulo the modulus.

    offsets[i] is the start offset of the segment in pass i, positions[i]
    the first period index it occupies in that pass.
    """
    gate_at = {}
    for start, first in zip(offsets, positions):
        offset = start
        for i, g in enumerate(segment):
            gate_at[first + i] = VALUE[g][offset]
            offset = (offset + SHIFT[g]) % 3
    low = [0] * (d + 1)
    for r in range(d):
        low[r + 1] = (64 * low[r] + gate_at.get(r, 0)) % modulus
    up = [0] * (d + 1)
    power = 1
    for r in range(d - 1, -1, -1):
        up[r] = (up[r + 1] + gate_at.get(r, 0) * power) % modulus
        power = power * 64 % modulus
    return low, up


def split_hits(h, modulus, sample=0):
    """Meet-in-the-middle version of direct_hits; optionally test the split on sampled words."""
    h1 = h // 2
    h2 = h - h1
    d = 3 * h
    first = {t: [w for w in product(range(64), repeat=h1) if word_shift(w) == t] for t in range(3)}
    second = {t: [w for w in product(range(64), repeat=h2) if word_shift(w) == t] for t in range(3)}
    hits, words = Counter(), 0
    rng = random.Random(h)
    for t1, t2 in product(range(3), repeat=2):
        tau = (t1 + t2) % 3
        if tau == 0:
            continue
        words += len(first[t1]) * len(second[t2])
        starts1 = [i * tau % 3 for i in range(3)]
        starts2 = [(i * tau + t1) % 3 for i in range(3)]
        pos1 = [i * h for i in range(3)]
        pos2 = [i * h + h1 for i in range(3)]
        table1 = [parts(w, starts1, pos1, d, modulus) for w in first[t1]]
        table2 = [parts(w, starts2, pos2, d, modulus) for w in second[t2]]
        for _ in range(sample):
            a, b = rng.randrange(len(first[t1])), rng.randrange(len(second[t2]))
            gates = period(first[t1][a] + second[t2][b])
            for r in range(d):
                low = sum(g * 64 ** (r - 1 - j) for j, g in enumerate(gates[:r]))
                up = sum(g * 64 ** (d - 1 - j) for j, g in enumerate(gates) if j >= r)
                assert (table1[a][0][r] + table2[b][0][r] - low) % modulus == 0
                assert (table1[a][1][r] + table2[b][1][r] - up) % modulus == 0
        for r in range(d):
            need_low = Counter((-pow(64, r, modulus) - low[r]) % modulus for low, _ in table1)
            need_up = Counter((1 - up[r]) % modulus for _, up in table1)
            hits[r, 0] += sum(need_low.get(low[r], 0) for low, _ in table2)
            hits[r, 1] += sum(need_up.get(up[r], 0) for _, up in table2)
    return words, hits


# 1. One pass restores the offset: the modulus is 64^h + 1.
for h in range(1, 6):
    f = factor(64 ** h + 1)
    check(f"64^{h}+1 = {f}: odd, prime to 3, prime powers <= {LIMIT}",
          all(p >= 5 and is_prime(p) and p ** e <= LIMIT for p, e in f.items()))

# 2. Three passes, h <= 3: the modulus is 64^(3h) + 1.
for h in range(1, 4):
    f = factor(64 ** (3 * h) + 1)
    check(f"64^{3 * h}+1 = {f}: prime powers <= {LIMIT}",
          all(p >= 5 and is_prime(p) and p ** e <= LIMIT for p, e in f.items()))

# 3. The divisors S_4 and S_5.
S = {4: (97, 257, 577, 673), 5: (13, 37, 41, 61, 109, 181, 1321, 54001)}
for h, primes in S.items():
    s = 1
    for p in primes:
        s *= p
    check(f"S_{h} = {s} is squarefree, its primes lie in [5, {LIMIT}] and S_{h} | 64^{3 * h}+1",
          len(set(primes)) == len(primes) and all(is_prime(p) and 5 <= p <= LIMIT for p in primes)
          and (64 ** (3 * h) + 1) % s == 0)

# 4. The last base-4 digit of a period is 0 or 3, so U != 1.
check("every period of 1 or 2 frames ends in an arithmetic digit 0 or 3",
      all(period(w)[-1] % 4 in (0, 3) for h in (1, 2) for w in product(range(64), repeat=h)))

# 5. Calibrate the split count against direct enumeration.
for h, modulus in ((2, 17), (3, 13 * 37)):
    w_direct, direct = direct_hits(h, modulus)
    w_split, split = split_hits(h, modulus, sample=20)
    check(f"h = {h}, modulus {modulus}: {w_direct} offset-moving words, "
          f"{sum(direct.values())} hits by direct and split counts",
          w_direct == w_split and direct == split and sum(direct.values()) > 0)

# 6. No address is divisible by S_4 or S_5.
def moving_words(h):
    """Number of h-frame words whose pass moves the offset, by convolution of gate shifts."""
    counts = [1, 0, 0]
    for _ in range(h):
        counts = [sum(counts[(t - SHIFT[g]) % 3] for g in range(64)) for t in range(3)]
    return 64 ** h - counts[0]


for h in (4, 5):
    s = 1
    for p in S[h]:
        s *= p
    words, hits = split_hits(h, s, sample=8)
    check(f"h = {h}: {words} offset-moving words, {2 * 3 * h * words} (word, phase, parity) cases, "
          f"{sum(hits.values())} divisible by S_{h}",
          words == moving_words(h) and sum(hits.values()) == 0)

# 7. The comparison lemma for y = lnln n > 30, and the range of Morrill and Platt.
c = Fraction(94243, 10 ** 7)
check("ln 300000 < 12.62 and e^-30 < 10^-13 (30 > 13 ln 10)",
      log(LIMIT) < 12.62 - 1e-3 and 30 - 13 * log(10) > 0.06)
lhs = Fraction(1262, 100) * Fraction(1, 10 ** 13) / 30 + c / 30 ** 3
check(f"12.62 e^-30 / 30 + 0.0094243 / 30^3 < (4/5) / 300000  ({float(lhs):.4g} < {0.8 / LIMIT:.4g})",
      lhs < Fraction(4, 5) / LIMIT)
check("e^30 < 10^13.11485, so every n with lnln n <= 30 satisfies n <= 10^(10^13.11485)",
      13.11485 * log(10) - 30 > 0.19)

print(f"PASS {CHECKS} checks")
