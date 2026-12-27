#!/usr/bin/env python3
"""Which four preturns identify a zeta zero in [992,1008] when one pair is corrupt?

Needs python-flint 0.9.0 (ball arithmetic).  See zero-table-menus.md.
"""
from itertools import combinations
from flint import acb, arb, ctx

ctx.prec = 192
checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def near(x, text):
    """The ball x begins with the decimals in text."""
    unit = arb(10)**(-len(text.split(".")[1]))
    return arb(text) <= x and x < arb(text) + unit


def rank(x):
    return int(arb(x).zeta_nzeros().unique_fmpz())


first, last = rank(992)+1, rank(1008)
zero = {n: z.imag for n, z in zip(range(first, last+1), acb.zeta_zeros(first, last-first+1))}
check("zeros in [992,1008] are numbers 643 to 654, counted with multiplicity", (first, last) == (643, 654))
check("the twelve ordinates are separated and lie in the window",
      all(zero[n] < zero[n+1] for n in range(643, 654)) and zero[643] > 992 and zero[654] < 1008)
check("(gamma_644 - gamma_643)/2 = 0.242942310355...", near((zero[644]-zero[643])/2, "0.242942310355"))
check("no other neighbours are closer", all(zero[n+1]-zero[n] > zero[644]-zero[643] for n in range(644, 654)))

BETA = -(arb(-7)/25).acos()
check("one preturn shifts the doubled angle by beta, cos = -7/25, sin = -24/25",
      BETA.cos().overlaps(arb(-7)/25) and BETA.sin().overlaps(arb(-24)/25))


def reading(t, sign):
    return 15*abs(t.sin())/(34+16*sign*t.cos())


def angle(height, p, j):
    return 2*height*arb(p).log() + j*BETA


def larger(a, b):
    if a > b:
        return a
    if b > a:
        return b
    return a.max(b)


# largest coordinate difference D[p,pair,j]
PRIMES = (2, 3, 5, 7, 11, 13)
pairs = list(combinations(zero, 2))
menus = list(combinations(range(9), 4))
D = {}
for p in PRIMES:
    val = {(n, j, s): reading(angle(zero[n], p, j), s) for n in zero for j in range(9) for s in (1, -1)}
    for a, b in pairs:
        for j in range(9):
            D[p, (a, b), j] = larger(*(abs(val[a, j, s]-val[b, j, s]) for s in (1, -1)))


def second(vals):
    """Second smallest of four balls; refuses to guess an undecided order."""
    v = sorted(vals, key=lambda x: float(x.mid()))
    assert v[0] < v[1] < v[2]
    return v[1]


radius = {}
compared = 0
for p in PRIMES:
    for menu in menus:
        rows = sorted(((second([D[p, pr, j] for j in menu]), pr) for pr in pairs),
                      key=lambda r: float(r[0].mid()))
        compared += len(rows)
        assert all(rows[0][0] < r[0] for r in rows[1:])
        radius[p, menu] = (rows[0][0]/2, rows[0][1])
check("6*126 = 756 menus, 66 pairs of zeros each, every comparison decided",
      len(radius) == 756 and compared == 756*66)
BEST = [(2, (0, 1, 6, 8)), (2, (1, 5, 6, 8))]
r0 = radius[BEST[0]][0]
check(f"menus {{0,1,6,8}} and {{1,5,6,8}} at p = 2 have critical radius 0.02318143427... ({r0.str(20)})",
      all(near(radius[b][0], "0.02318143427") and radius[b][0].overlaps(r0) for b in BEST))
check("both are decided by zeros 645 and 651 at preturn 6, so the two radii are the same number",
      all(radius[b][1] == (645, 651)
          and (second([D[2, (645, 651), j] for j in b[1]])-D[2, (645, 651), 6]).contains(0)
          and all(D[2, (645, 651), j] > D[2, (645, 651), 6] or D[2, (645, 651), j] < D[2, (645, 651), 6]
                  for j in b[1] if j != 6) for b in BEST))
rest = [v[0] for k, v in radius.items() if k not in BEST]
LIMIT = arb("0.022267924")
check("the other 754 menus have critical radius below 0.022267924",
      len(rest) == 754 and all(x < LIMIT for x in rest))

# ---- each candidate may shift its height by at most 1/1000
H = arb(1)/1000


def low_block(a, b, j):
    """Lower bound for the largest coordinate difference over two height boxes."""
    return max((abs(reading(angle(a, 2, j), s)-reading(angle(b, 2, j), s)).lower() for s in (1, -1)),
               key=float)


def box(x, i, n):
    return x + H*(arb(2*i+1-n)/n) + arb(0, H/n)


jit = {}
for _, menu in BEST:
    a, b = zero[645], zero[651]
    # value at the corner where both heights are lowest
    corner = {j: larger(*(abs(reading(angle(a-H, 2, j), s)-reading(angle(b-H, 2, j), s)) for s in (1, -1)))
              for j in menu}
    v = second(corner.values())
    assert (v-corner[6]).contains(0) and all(corner[j] > corner[6] or corner[j] < corner[6]
                                             for j in menu if j != 6)
    jit[menu] = corner[6]/2
    # preturn 6: some label has a difference of fixed sign, monotone in both heights,
    # and smallest when both heights are lowest
    A, B = angle(a+arb(0, H), 2, 6), angle(b+arb(0, H), 2, 6)
    done = False
    for s in (1, -1):
        d = reading(A, s)-reading(B, s)
        if not (d > 0 or d < 0):
            continue
        sg = 1 if d > 0 else -1

        def slope(t):                               # sign of the derivative of the reading
            w = (34*t.cos()+16*s)*t.sin()
            assert w > 0 or w < 0
            return 1 if w > 0 else -1
        at = abs(reading(angle(a-H, 2, 6), s)-reading(angle(b-H, 2, 6), s))
        if sg*slope(A) > 0 and sg*slope(B) < 0 and (at-corner[6]).contains(0):
            done = True
    assert done
    big = sum(1 for j in menu if j != 6
              and low_block(a+arb(0, H), b+arb(0, H), j) > corner[6].upper())
    assert big >= 2
    check(f"menu {menu}: zeros 645 and 651 with height errors 0.001 first agree at 0.02277449154... "
          f"({jit[menu].str(20)})", near(jit[menu], "0.02277449154"))
    for x, y in pairs:
        if (x, y) == (645, 651):
            continue
        n = 1
        while True:
            ok = True
            for i in range(n):
                for k in range(n):
                    lows = sorted((low_block(box(zero[x], i, n), box(zero[y], k, n), j) for j in menu), key=float)
                    ok = ok and lows[1]/2 > jit[menu]
            if ok:
                break
            n *= 2
            assert n <= 64
    check(f"menu {menu}: the other 65 pairs need a larger reading error", True)
check("the other 754 menus stay below this value even without height errors", all(LIMIT < x for x in jit.values()))
print(f"PASS {checks} checks")
