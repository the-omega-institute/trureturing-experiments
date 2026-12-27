"""Check program for strip-total-count-fit.md (standard library only)."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from exact_tools import a_interval, check, finish, mul, sub

a = a_interval()


def histogram(word, n):
    """Counts of ones in all cyclic windows of length n."""
    p = len(word)
    turns, rest = divmod(n, p)
    prefix = [0]
    for b in word + word:
        prefix.append(prefix[-1] + b)
    return Counter(turns * sum(word) + prefix[j + rest] - prefix[j] for j in range(p))


def excursion(p, n):
    """The binary word with b[j+n]-b[j] = +1,+1,-1,-1 at j = -2,-1,0,1 and 0 elsewhere."""
    jump = {p - 2: 1, p - 1: 1, 0: -1, 1: -1}
    word, seen = [None] * p, 0
    for start in range(p):
        if word[start] is not None:
            continue
        seen += 1
        options = []
        for value in (0, 1):
            j, bits = start, []
            while True:
                bits.append((j, value))
                value += jump.get(j, 0)
                j = (j + n) % p
                if j == start:
                    break
            if value == bits[0][1] and all(b in (0, 1) for _, b in bits):
                options.append(bits)
        assert len(options) == 1
        for j, b in options[0]:
            word[j] = b
    return word, seen


expected = {1: (8, 1, 15, 2), 2: (63, 8, 118, 15), 3: (496, 63, 929, 118), 4: (3905, 496, 7314, 929)}
q, u, s, v = 1, 0, 2, 1
for k in range(1, 5):
    q, u, s, v = 8 * q - u, q, 8 * s - v, s
    check(f"level {k}: counts (q,u,s,v)", (q, u, s, v), expected[k])
    n, K = 4 * q + 2 * s, 4 * u + 2 * v
    x = sub(K, mul(n, a))
    ell = F(2, q)
    check(f"level {k}: qv-su = 1, s = 2q-u, 3q < 2s < 4q, 0 < x < 2/q",
          q * v - s * u == 1 and s == 2 * q - u and 3 * q < 2 * s < 4 * q and 0 < x[0] and x[1] < ell)
    lower = [((j + 1) * u) // q - (j * u) // q for j in range(q)]
    check(f"level {k}: slope {u}/{q} word has {q - 2} counts K and 2 counts K-1",
          histogram(lower, n) == {K: q - 2, K - 1: 2})
    word, cycles = excursion(s, n)
    h = histogram(word, n)
    if k % 2:
        check(f"level {k}: one cycle, exceptional word has weight v, counts",
              (cycles, sum(word) == v, dict(h)), (1, True, {K: s - 3, K + 1: 2, K + 2: 1}))
        score = F(3, s)
    else:
        check(f"level {k}: two cycles, forced weight {sum(word)} is even, v = {v} is odd",
              cycles == 2 and sum(word) % 2 == 0 and v % 2 == 1)
        score = ell
    gap = mul(sub(ell, x), score / ell)
    print(f"      n={n} K={K} distance in [{float(gap[0]):.12f}, {float(gap[1]):.12f}]")
    if k == 1:
        best, improving, total = F(1), Counter(), 0
        for p in range(1, s + 1):
            for bits in product((0, 1), repeat=p):
                hist = histogram(list(bits), n)
                off = p - hist[K]
                best = min(best, (score / ell * hist[K - 1] + off - hist[K - 1]) / p)
                total += 1
                if F(off, p) < ell:
                    improving[p, tuple(sorted(hist.items()))] += 1
        check("level 1, all binary words of period <= 15: number of words", total, 65534)
        check("   smallest value of the test function", best, score)
        check("   words with more mass at K: the 15 shifts of the exceptional word",
              dict(improving), {(15, ((8, 12), (9, 2), (10, 1))): 15})
    if k == 2:
        check("n = 488, K = 62, distance 0.015873082527 to 12 digits",
              (n, K) == (488, 62) and all(abs(g - F("0.015873082527")) < F(1, 2 * 10 ** 12) for g in gap))
    if k == 3:
        check("n = 3842, K = 488, distance 0.001614639507 to 12 digits",
              (n, K) == (3842, 488) and all(abs(g - F("0.001614639507")) < F(1, 2 * 10 ** 12) for g in gap))
        check("exceptional word: counts 488, 489, 490 at 926, 2, 1 starts",
              dict(h), {488: 926, 489: 2, 490: 1})
        single = sub(ell, x)
        check("slope 63/496 word alone: 0.00201612917",
              all(abs(g - F("0.00201612917")) < F(1, 2 * 10 ** 11) for g in single))
        # the mixture attains the distance: compare all masses
        w = mul(x, 1 / ell)
        above = mul(sub(1, w), F(3, s))
        check("the mixture with weight qx/2 attains it: mass above K equals the distance",
              max(above[0], gap[0]) <= min(above[1], gap[1]))

# --- share error 0.049 gives a phase error below 0.6 rad ---
e, r = F("0.049"), F(3, 5)
check("128 * 0.049^2 = 0.307328 < (0.6 - 0.6^3/6)^2 <= sin(0.6)^2",
      128 * e * e == F("0.307328") and 128 * e * e < (r - r ** 3 / 6) ** 2)
finish()
