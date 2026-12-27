"""Checks for touching-cell-copies.md.

Run with python-flint 0.9.0. Loads ../replay/robin-erasure-tomography.py for the
Klein64 cell vertices. Prints PASS <n> checks.
"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz

ctx.prec = 180
replay = run_path(str(Path(__file__).resolve().parent.parent / "replay" / "robin-erasure-tomography.py"))
vertices = replay["vertices"]
ctx.prec = 180
C = arb.const_euler().exp()
h = arb(64).log()
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def address(gates):
    q = 1
    for g in gates:
        q = 64 * q + g
    return q


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def D(n):
    return arb(int(fmpz(n).divisor_sigma(1))) / n


def R(n):
    return C * arb(n).log().log() - D(n)


def odd(n):
    while n % 2 == 0:
        n //= 2
    return n


def factor(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def ray(q, K=6):
    return [R(64**k * q) for k in range(K)]


def unique_min_at_one(q):
    r = ray(q)
    H = 2 * D(odd(q))
    tail = C * (arb(64**2 * q)).log().log() - H
    return all(bool(r[1] < r[k]) for k in (0, 2)) and bool(tail > r[1]), r, tail


def Rk(q, k):
    """R(64^k q) from the factorization: D(64^k q) = D(2^(a+6k)) D(odd q)."""
    a = (q & -q).bit_length() - 1
    return C * (arb(q).log() + k * h).log() - (2 - arb(2) ** (-a - 6 * k)) * D(odd(q))


def probe_gap(q, p, K=2000):
    """Upper bound for sup_k |R(64^k q) - R(64^k p)| when v_2(q) = v_2(p)."""
    assert (q & -q) == (p & -p)
    best = max(abs(Rk(q, k) - Rk(p, k)).upper() for k in range(K))
    # for k >= K the scale term is at most C |ln q - ln p| / (K h) and the odd parts give at most 2 |D(odd q) - D(odd p)|
    tail = C * abs(arb(q).log() - arb(p).log()) / (K * h) + 2 * abs(D(odd(q)) - D(odd(p)))
    return max(best, tail.upper())


# the shared edge
a, b = address((15, 3, 2)), address((15, 3, 14))
check((a, b) == (323778, 323790), "gates (15,3,2), (15,3,14) give 323778, 323790")
check(factor(a) == [(2, 1), (3, 1), (7, 1), (13, 1), (593, 1)] and
      factor(b) == [(2, 1), (3, 1), (5, 1), (43, 1), (251, 1)], "factorizations")
Va, Vb = vertices(a), vertices(b)
common = set(Va) & set(Vb)
check(common == {(104, 45, 31), (48, 21, 14)}, "the two cells share exactly the edge (104,45,31)-(48,21,14)")
v = cross((104, 45, 31), (48, 21, 14))
others = [x for x in Va if x not in common] + [x for x in Vb if x not in common]
check(v == (-21, 32, 24) and [dot(v, x) for x in others] == [8, -16], "normal (-21,32,24) separates (64,28,19) and (120,52,35)")
ok_a, ra, ta = unique_min_at_one(a)
ok_b, rb, tb = unique_min_at_one(b)
check(ok_a and ok_b, "both rays have their unique minimum at k = 1")
check(bool(ra[1] > arb("1.75528002")) and bool(ra[1] < arb("1.75528003")) and
      bool(rb[1] > arb("1.75540530")) and bool(rb[1] < arb("1.75540532")), "the two minima")
check(bool(ra[1] < arb("1.75534")) and bool(rb[1] > arb("1.75534")), "the minima lie on both sides of 1.75534")
check(bool(ra[0] > arb("2.05")) and bool(rb[0] > arb("2.05")) and bool(ta > arb("2.13")) and bool(tb > arb("2.13")),
      "margins above 2.05 at k = 0 and above 2.13 from k = 2")
gap = probe_gap(a, b)
check(gap < arb("0.000127045") and arb("0.000127045") < arb(2) / 1024, "every probe differs by less than 0.000127045 < 2/1024")

# the shared vertex
c, d = address((11, 60, 9)), address((11, 60, 15))
check((c, d) == (311049, 311055), "gates (11,60,9), (11,60,15) give 311049, 311055")
check(factor(c) == [(3, 2), (17, 1), (19, 1), (107, 1)] and factor(d) == [(3, 1), (5, 1), (89, 1), (233, 1)],
      "factorizations")
Vc, Vd = vertices(c), vertices(d)
check(set(Vc) & set(Vd) == {(132, 29, 80)}, "the two cells share exactly the vertex (132,29,80)")
w = (19, -12, -27)
check(dot(w, (132, 29, 80)) == 0 and [dot(w, x) for x in Vc if x != (132, 29, 80)] == [1, 5]
      and [dot(w, x) for x in Vd if x != (132, 29, 80)] == [-7, -9], "the plane with normal (19,-12,-27) touches both only at e")
ok_c, rc, tc = unique_min_at_one(c)
ok_d, rd, td = unique_min_at_one(d)
check(ok_c and ok_d, "both rays have their unique minimum at k = 1")
check(bool(rc[1] > arb("1.80126242")) and bool(rc[1] < arb("1.80126244")) and
      bool(rd[1] > arb("1.80132666")) and bool(rd[1] < arb("1.80132668")) and
      bool(rc[1] < arb("1.80130")) and bool(rd[1] > arb("1.80130")), "the minima lie on both sides of 1.80130")
check(bool(rc[0] > arb("2.89")) and bool(rd[0] > arb("2.89")) and bool(tc > arb("2.16")) and bool(td > arb("2.16")),
      "margins above 2.89 at k = 0 and above 2.16 from k = 2")
check(probe_gap(c, d) < arb("0.000065405"), "every probe differs by less than 0.000065405")

# the two inequalities used for the lower bounds
check(all((1 - dd**2 / L) ** L >= 1 - dd**2 for dd in (Fraction(1, 10), Fraction(1, 2)) for L in (1, 2, 7, 200)),
      "(1 - d^2/L)^L >= 1 - d^2")
check(all(bool((1 - (1 - F).sqrt()) / 2 >= F / 4) for F in (arb("0.01"), arb("0.5"), arb(1))),
      "Helstrom error for pure states is at least a quarter of the squared overlap")

print(f"PASS {checks} checks")
