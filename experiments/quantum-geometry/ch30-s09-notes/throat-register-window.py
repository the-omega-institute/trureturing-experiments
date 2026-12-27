"""Check program for throat-register-window.md (standard library only, exact arithmetic)."""
from fractions import Fraction as F
from functools import cmp_to_key

from exact_tools import a_interval, binary_word, check, finish, floor_a


def sign(p, q):
    """Sign of p + q*lam for integers or rationals p, q, lam = 4 - sqrt 15."""
    r = p + 4 * q                      # p + q*lam = r - q*sqrt 15
    if q == 0 or r * q <= 0:
        v = r if r else -q
        return (v > 0) - (v < 0)
    d = r * r - 15 * q * q
    return ((d > 0) - (d < 0)) * (1 if r > 0 else -1)


def fl(p, q):
    """floor(p + q*lam), p rational with small denominator."""
    lo, hi = a_interval()
    v = (p + q * lo).__floor__()
    n = next(n for n in (v - 1, v, v + 1) if sign(p - n, q) >= 0 and sign(p - n - 1, q) < 0)
    return n


H = 63


def nu(n):
    n, k = abs(n), 0
    while n % 2 == 0:
        n, k = n // 2, k + 1
    return k


def letter(d):
    return floor_a(d + 1) - floor_a(d)


word = binary_word(5)
check("the substitution word agrees with the floor letters (30744 letters)",
      len(word) == 30744 and all(int(c) == letter(d) for d, c in enumerate(word)))

# --- the address 487936 ---
r = 487936
d1, d2 = r - 1, 2 * r - 1
check("r = 487936 has 2-adic valuation 9", nu(r), 9)
check("depths, residues modulo 512, signs", (d1, d2, d1 % 512, d2 % 512, (-1) ** d1, (-1) ** d2),
      (487935, 975871, 511, 511, -1, -1))
w1, w2 = ([letter(d + j) for j in range(H + 1)] for d in (d1, d2))
places = [1, 8, 16, 24, 32, 40, 48, 56]
check("both 63-letter windows read M exactly at 1, 8, 16, ..., 56",
      [[j for j in range(H) if w[j]] for w in (w1, w2)], [places, places])
check("the next letters are M and S", (w1[H], w2[H]), (1, 0))
check("no 3j - 4 with 0 <= j <= 63 is a multiple of 512", all((3 * j - 4) % 512 for j in range(H + 1)))
check("equal colours at offsets 0..63 for all r = 512 k mod 4096, k = 1..7",
      all(nu(3 * (s - 1 + j) - 1) == nu(3 * (2 * s - 1 + j) - 1) == nu(3 * j - 4)
          for s in range(512, 4096, 512) for j in range(H + 1)))
check("residues with valuation 9, 10 or 11 modulo 4096",
      [s for s in range(1, 4096) if 9 <= nu(s) <= 11], list(range(512, 4096, 512)))

# --- all phases: cuts of theta and of 2 theta, as p + q*lam ---
cuts = {(F(0), F(0)), (F(1), F(0))}
for j in range(-1, H + 1):
    n = fl(0, -j)
    c = (F(-n), F(-j))                  # the point {-j lam}
    cuts.add(c)
    for m in (0, 1):
        cuts.add(((c[0] + m) / 2, c[1] / 2))
cuts = sorted(cuts, key=cmp_to_key(lambda x, y: sign(x[0] - y[0], x[1] - y[1])))
check("all cuts lie in [0, 1]", cuts[0] == (0, 0) and cuts[-1] == (1, 0))


def window(p, q):
    v = [fl(p, q + j) for j in range(-1, H + 1)]
    return [y - x for x, y in zip(v, v[1:])]


split = []
for lo, hi in zip(cuts, cuts[1:]):
    u, v = window(*lo), window(2 * lo[0], 2 * lo[1])
    if u[:H] == v[:H] and u[H] != v[H]:
        split.append((lo, hi))
joined = all(x[1] == y[0] for x, y in zip(split, split[1:]))
# delta = 63 lam - 8; 1 - delta = 9 - 63 lam; 1 - delta/2 = 5 - 63 lam/2
check(f"among {len(cuts) - 1} phase cells the splitting ones fill exactly [1 - delta, 1 - delta/2)",
      joined and (split[0][0], split[-1][1]) == ((F(9), F(-63)), (F(5), F(-63, 2))))
check("delta > 0 and delta = 244 - 63 sqrt 15", sign(-8, 63) > 0 and 63 * 4 - 8 == 244)
n = fl(0, r)
check("the phase of r = 487936 lies in the splitting interval",
      sign(-n - 9, r + 63) >= 0 and sign(-n - 5, r + F(63, 2)) < 0)
check("register mass", 7 * F(1, 2) / 4096, F(7, 8192))
finish()
