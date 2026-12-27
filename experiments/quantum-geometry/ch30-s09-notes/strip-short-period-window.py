"""Check program for strip-short-period-window.md (standard library only)."""
from fractions import Fraction as F
from itertools import combinations

from exact_tools import (CHILDREN, add, binary_word, check, div, finish, floor_a, log, mul, pi, sub)


def cos_t(t):
    return (1 - t * t) / (1 + t * t)


def sin_t(t):
    return 2 * t / (1 + t * t)


# --- clock gap of the two waist routes, from the half-angle tangents ---
one, two = (F(1, 3), F(3, 14)), (F(1, 18), F(1, 21), F(11, 24))


def total(legs):
    t = F(0)
    for x in legs:
        t = (t + x) / (1 - t * x)
    return t


c1 = cos_t(one[0]) * cos_t(one[1])
c2 = cos_t(two[0]) * cos_t(two[1]) * cos_t(two[2])
check("equal total length: half-angle tangents", (total(one), total(two)), (F(23, 39), F(23, 39)))
check("equal end overlap", c1 == c2 + sin_t(two[0]) * sin_t(two[2]) == F(748, 1025))
check("ratio of the cosine products", c1 / c2, F(3757, 3325))

# --- every surviving triple of 7, 11, 19, 29 needs an arc longer than 2.4 ---
gap = log(F(3757, 3325))
two_pi = mul(2, pi())
kappa = mul(4, mul((F("43.327072"), F("43.327074")), add(gap, (F("-0.0036"), F("0.0036")))))
floor_values = {(7, 11, 19): F("3.0032"), (7, 11, 29): F("2.7159"),
                (7, 19, 29): F("3.3507"), (11, 19, 29): F("2.40478")}
for triple in combinations((7, 11, 19, 29), 3):
    pts = []
    for p in triple:
        turn = div(mul(kappa, log(F(p, triple[0]))), two_pi)
        n = turn[0].__floor__()
        assert turn[1] < n + 1
        pts.append((turn[0] - n, turn[1] - n, p, n))
    pts.sort()
    assert all(a[1] < b[0] for a, b in zip(pts, pts[1:]))
    largest = F(0)
    for k in range(3):
        a, b = pts[k], pts[(k + 1) % 3]
        gap_turns = add(div(mul(kappa, log(F(b[2], a[2]))), two_pi), a[3] - b[3] + (k == 2))
        assert gap_turns[0] > 0
        largest = max(largest, gap_turns[1])
    arc = mul(two_pi, 1 - largest)[0]
    check(f"{triple}: shortest covering arc > {float(floor_values[triple])} > 2.4 for all |t| <= 0.0036",
          arc > floor_values[triple] > F("2.4"))

# --- the binary strip word and its short periods ---
check("the nine child words become S^7 M, and S^6 M for Gamma",
      all("".join("M" if c == "Gamma" else "S" for c in w) == ("SSSSSSM" if p == "Gamma" else "SSSSSSSM")
          for p, w in CHILDREN.items()))
word = binary_word(5)
check("length of the fifth iterate", len(word), 30744)
check("it equals the floor word of slope 4 - sqrt 15",
      all(int(b) == floor_a(i + 1) - floor_a(i) for i, b in enumerate(word)))
for n, hits in ((1360, [433]), (1361, [])):
    first = {}
    for i in range(len(word) - n + 1):
        first.setdefault(word[i:i + n], i)
    check(f"number of factors of length {n} (the maximum n + 1)", len(first), n + 1)
    found = [(i, d) for w, i in first.items() for d in range(1, 496) if w[d:] == w[:-d]]
    check(f"shifts d <= 495 for which a factor of length {n} is d-periodic", [d for _, d in found], hits)
    for i, d in found:
        print(f"      start {i}, shift {d}")
finish()
