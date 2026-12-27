#!/usr/bin/env python3
"""Independent numeric audit of section 38.68 (two-cut product measure, 6656 budget,
dark-ring coset [2113], rotation curves, 63K + 1 count, void refresh surplus).

The first cut is enumerated on {0,...,15}^3, the second cut is recomputed from the
4096-word monoid, and the arc-complex statements use the twelve-arc complex.  Only
integers and fractions are used.  Usage:
    python3 ch38-s68-num-audit.py              # normal run
    python3 ch38-s68-num-audit.py --mutate ID  # control: claim ID must turn DIFFERENT
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fractions import Fraction  # noqa: E402
from functools import reduce  # noqa: E402
from itertools import product  # noqa: E402
from math import gcd  # noqa: E402

from ch38_s65_s68_num_audit_common import (ACT, ArcComplex, Audit, DELTA8, percent, popcount,  # noqa: E402
                               round_decimal)

A = Audit("38.68")
WORDS = range(4096)


def pct(q, places):
    return percent(q, places)


# ---------------------------------------------------------------- first cut on {0..15}^3
open_axis = [g for g in range(16) if g % 8 != 7]
defect_axis = [g for g in range(16) if g % 8 == 7]
A.check("s68-01", "single axis: #open slots; open share; defect slots; defect share",
        (14, Fraction(7, 8), (7, 15), Fraction(1, 8)),
        (len(open_axis), Fraction(len(open_axis), 16), tuple(defect_axis), Fraction(len(defect_axis), 16)))
cav = [g for g in product(range(16), repeat=3) if all(x % 8 != 7 for x in g)]
n_cav = len(cav)
A.check("s68-02", "|Omega_cav|; 14^3; share; (7/8)^3; percent (4 and 2 places)",
        (2744, 2744, Fraction(343, 512), Fraction(343, 512), "66.9922", "66.99"),
        (n_cav, 14 ** 3, Fraction(n_cav, 4096), Fraction(7, 8) ** 3, pct(Fraction(n_cav, 4096), 4),
         pct(Fraction(n_cav, 4096), 2)))
n_def = 4096 - n_cav
A.check("s68-03", "|Omega_def|; share; 1 - 343/512; percent (4 places)",
        (1352, Fraction(169, 512), Fraction(169, 512), "33.0078"),
        (n_def, Fraction(n_def, 4096), 1 - Fraction(343, 512), pct(Fraction(n_def, 4096), 4)))
f2730, n, p = [], 2730, 2
while n > 1:
    while n % p == 0:
        f2730.append(p)
        n //= p
    p += 1
A.check("s68-04", "8^3 - 7^3; equals 13^2; 16 - 3; factorisation of 2730; hex of 2730",
        (169, True, 13, (2, 3, 5, 7, 13), "0xaaa"),
        (8 ** 3 - 7 ** 3, 8 ** 3 - 7 ** 3 == 13 ** 2, 16 - 3, tuple(f2730), hex(2730)))
# von Staudt-Clausen anchor: Bernoulli numbers from sum_{k=0}^{m} C(m+1, k) B_k = 0, exact fractions
from math import comb  # noqa: E402
bern = [Fraction(1)]
for m in range(1, 13):
    bern.append(-sum(comb(m + 1, k) * bern[k] for k in range(m)) / (m + 1))
vsc = tuple(q for q in range(2, 14) if all(q % t for t in range(2, q)) and 12 % (q - 1) == 0)
A.check("s68-04b", "denominator of B_12; primes p such that p - 1 divides 12 (von Staudt-Clausen)",
        (2730, (2, 3, 5, 7, 13)), (bern[12].denominator, vsc))
A.info("s68-04c", "B_12 (exact)", bern[12])
# 512-class quotient: reading (a) g -> g mod 8 on every axis; reading (b) g -> g // 2.
cls_a = {}
for g in product(range(16), repeat=3):
    cls_a.setdefault(tuple(x % 8 for x in g), []).append(all(x % 8 != 7 for x in g))
const_a = all(len(set(v)) == 1 for v in cls_a.values())
cav_classes = sum(1 for v in cls_a.values() if v[0])
A.check("s68-05", "octave quotient g -> g mod 8: #classes; fibre size; predicate constant on classes; "
        "#cavity classes; #defect classes",
        (512, 8, True, 343, 169),
        (len(cls_a), len(next(iter(cls_a.values()))), const_a, cav_classes, len(cls_a) - cav_classes))
cls_b = {}
for g in product(range(16), repeat=3):
    cls_b.setdefault(tuple(x // 2 for x in g), []).append(all(x % 8 != 7 for x in g))
A.info("s68-05b", "reading g -> g // 2: #classes; predicate constant on classes",
       (len(cls_b), all(len(set(v)) == 1 for v in cls_b.values())))

# ---------------------------------------------------------------- second cut (recomputed from the monoid)
D8 = frozenset(DELTA8)
S_gl = frozenset(h for h in WORDS if any(ACT[h][x] == x for x in range(64)))
S_cl = frozenset(h for h in WORDS if any(ACT[h][x] == x for x in DELTA8))
S_dark = S_gl - S_cl
fixset = lambda h: frozenset(x for x in range(64) if ACT[h][x] == x)  # noqa: E731
A.check("s68-06", "|S_gl|; |S_cl|; |S_dark|; 13^3 - 7^3; H = 0 fixes 0 in Delta8; Fix(42) and Fix(2709) avoid Delta8",
        (2197, 343, 1854, 1854, True, True),
        (len(S_gl), len(S_cl), len(S_dark), 13 ** 3 - 7 ** 3, 0 in fixset(0) and 0 in D8,
         not (fixset(42) & D8) and not (fixset(2709) & D8) and bool(fixset(42)) and bool(fixset(2709))))
A.check("s68-07", "42*42; 2709*42; both unique fixed points", (42, 42, True),
        (ACT[42][42], ACT[2709][42], fixset(42) == fixset(2709) == frozenset({42})))
A.check("s68-08", "conditional shares (343/2197, 1854/2197); (7/13)^3", ((Fraction(343, 2197), Fraction(1854, 2197)),
                                                                        Fraction(343, 2197)),
        ((Fraction(len(S_cl), len(S_gl)), Fraction(len(S_dark), len(S_gl))), Fraction(7, 13) ** 3))

# ---------------------------------------------------------------- product measure 512 x 2197
total = 512 * len(S_gl)
de = Fraction(cav_classes * len(S_gl), total)
dm = Fraction((512 - cav_classes) * len(S_dark), total)
vis = Fraction((512 - cav_classes) * len(S_cl), total)
lcd = reduce(lambda a, b: a * b // gcd(a, b), (de.denominator, dm.denominator, vis.denominator))
A.check("s68-09", "product space size; 512 x 13; least common denominator of the three shares",
        (1124864, 6656, 6656), (total, 512 * 13, lcd))
A.check("s68-10", "dark energy share; numerator over 6656; 343 x 13; percent (4 and 2 places)",
        (Fraction(4459, 6656), 4459, 4459, "66.9922", "66.99"),
        (de, de * 6656, 343 * 13, pct(de, 4), pct(de, 2)))
A.check("s68-11", "dark matter share; over 6656; reduced; percent (4 and 2 places)",
        (Fraction(1854, 6656), 1854, Fraction(927, 3328), "27.8546", "27.85"),
        (dm, dm * 6656, dm, pct(dm, 4), pct(dm, 2)))
A.check("s68-12", "visible share; over 6656; percent (4 and 2 places); numerators sum to 6656",
        (Fraction(343, 6656), 343, "5.1532", "5.15", 6656),
        (vis, vis * 6656, pct(vis, 4), pct(vis, 2), (de + dm + vis) * 6656))
A.check("s68-13", "dark / visible; (13^3 - 7^3)/7^3; decimals (4, 3, 2 places); gcd(1854, 343)",
        (Fraction(1854, 343), Fraction(1854, 343), "5.4052", "5.405", "5.41", 1),
        (dm / vis, Fraction(13 ** 3 - 7 ** 3, 7 ** 3), round_decimal(dm / vis, 4), round_decimal(dm / vis, 3),
         round_decimal(dm / vis, 2), gcd(1854, 343)))
A.check("s68-14", "gcd(343, 6656); 6656 = 2^9 * 13", (1, True), (gcd(343, 6656), 6656 == 2 ** 9 * 13))

# ---------------------------------------------------------------- comparison with the page's Planck values
planck_ratio = Fraction(12000, 2237)    # 0.1200 / 0.02237
A.check("s68-15", "0.1200 / 0.02237 to 4, 3, 2 places", ("5.3643", "5.364", "5.36"),
        (round_decimal(planck_ratio, 4), round_decimal(planck_ratio, 3), round_decimal(planck_ratio, 2)))
cross = abs(1854 * 2237 - 343 * 12000)
A.check("s68-16", "|1854*2237 - 343*12000|; 343*12000; relative deviation below 0.77 %; percent (2 places)",
        (31398, 4116000, True, "0.76"),
        (cross, 343 * 12000, Fraction(cross, 343 * 12000) < Fraction(77, 10000), pct(Fraction(cross, 343 * 12000), 2)))
gaps = {"dark energy": de * 100 - Fraction(6847, 100), "matter": (dm + vis) * 100 - Fraction(3153, 100),
        "dark matter": dm * 100 - Fraction(2645, 100), "baryons": vis * 100 - Fraction(493, 100)}
A.check("s68-17", "model minus Planck for dark energy, in percentage points (2 places)", "-1.48",
        round_decimal(gaps["dark energy"], 2))
A.info("s68-17a", "model minus page Planck value (pp, 4 places): dark energy, matter, dark matter, baryons",
       tuple(round_decimal(gaps[k], 4) for k in ("dark energy", "matter", "dark matter", "baryons")))
A.check("s68-18", "model minus Planck in percentage points (2 places): dark energy, dark matter, baryons",
        ("-1.48", "1.40", "0.22"),
        tuple(round_decimal(gaps[k], 2) for k in ("dark energy", "dark matter", "baryons")))
# second algorithm for the gaps: full-resolution enumeration (4096 cells of {0..15}^3 times the
# 2197 solvable words, no 8:1 folding), then scaled-integer arithmetic in units of 1e-4 pp
n_vis = n_dm = n_de = 0
S_cl_set = set(S_cl)
for g in product(range(16), repeat=3):
    if all(x % 8 != 7 for x in g):
        n_de += len(S_gl)
        continue
    for h in S_gl:
        if h in S_cl_set:
            n_vis += 1
        else:
            n_dm += 1
den = 4096 * len(S_gl)


def gap_scaled(count, planck_hundredths):
    num = count * 1000000                      # share in units of 1e-4 percent
    share = (2 * num + den) // (2 * den)       # rounded to nearest
    return share - planck_hundredths * 100


A.info("s68-18b", "second algorithm (4096-cell enumeration, scaled integers, 1e-4 pp): gaps DE, DM, baryons",
       (gap_scaled(n_de, 6847), gap_scaled(n_dm, 2645), gap_scaled(n_vis, 493)))
A.check("s68-19", "every component gap is at most 1.5 pp", True,
        all(abs(g) <= Fraction(3, 2) for g in gaps.values()))
A.underdefined("s68-20", "Omega_c ~ 26.45 % and Omega_b ~ 4.93 % from Omega_c h^2 = 0.1200, Omega_b h^2 = 0.02237",
               "needs the Hubble parameter h, which the page does not give")
h2 = Fraction(6736, 10000) ** 2
A.info("s68-20a", "with the outside value h = 0.6736 (not on the page): 0.1200/h^2 and 0.02237/h^2 in percent",
       (pct(Fraction(1200, 10000) / h2, 2), pct(Fraction(2237, 100000) / h2, 2)))
A.check("s68-33", "model matter share (dark matter + visible) = 169/512; percent (4 places)",
        (Fraction(169, 512), "33.0078"), (dm + vis, pct(dm + vis, 4)))
A.info("s68-33a", "page Planck values: 68.47 + 31.53 (flat budget)", Fraction(6847 + 3153, 100))
A.check("s68-21", "dark share of the model in percent (0 places); 68.47 + 26.45 in percent (0 places)",
        ("95", "95"), (pct(de + dm, 0), round_decimal(Fraction(6847 + 2645, 100), 0)))

# ---------------------------------------------------------------- arc complex: dark-ring coset
for third in ("XZ", "ZX"):
    cx = ArcComplex(third)
    grads = frozenset(cx.d0(f) for f in range(64))
    ker_vis = frozenset(a for a in WORDS if cx.d1_wh(a) == 0)
    coset = ker_vis - grads
    ltop = lambda a: min(popcount(a ^ g) for g in grads)  # noqa: E731
    dark_in_ker = sum(1 for h in S_dark if cx.d1_wh(h) == 0)
    dark_in_ker_sph = sum(1 for h in S_dark if cx.d1(h) == 0)
    if third == "XZ":
        A.check("s68-22", "d1_vis(0) = 0; d1_vis(42) != 0; #dark words of M4096 inside ker d1_vis",
                (True, True, 27), (cx.d1_wh(0) == 0, cx.d1_wh(42) != 0, dark_in_ker))
        A.info("s68-22a", "other reading: #dark words inside ker d1 of the closed sphere (8 faces)", dark_in_ker_sph)
        A.check("s68-23", "|ker d1_vis|; #gradients; #non-gradient; 64 - 32; coset = 2113 + im d0",
                (64, 32, 32, 32, True),
                (len(ker_vis), len(ker_vis & grads), len(coset), 64 - 32, coset == frozenset(2113 ^ g for g in grads)))
        A.check("s68-24", "l_top(0); l_top on the coset; Hamming weights in the coset; #weight-3 representatives",
                (0, frozenset({3}), frozenset({3, 5, 7, 9}), 6),
                (ltop(0), frozenset(ltop(a) for a in coset), frozenset(popcount(a) for a in coset),
                 sum(1 for a in coset if popcount(a) == 3)))
        A.check("s68-25", "wt(2113); wt(2258); 2113 xor 2258 is a gradient", (3, 5, True),
                (popcount(2113), popcount(2258), (2113 ^ 2258) in grads))
        rates = frozenset(84 // (1 + popcount(a)) for a in coset)
        A.check("s68-26", "dtau([0]); dtau([2113]); raw rates floor(84/(1+wt)) over the coset; max raw rate",
                (84, 21, frozenset({21, 14, 10, 8}), 21),
                (84 // (1 + ltop(0)), 84 // (1 + ltop(2113)), rates, max(rates)))
    else:
        A.info("s68-22z", "ZX reading: d1_vis(42) != 0; #dark words in ker d1_vis; 2113 in the non-gradient coset",
               (cx.d1_wh(42) != 0, dark_in_ker, 2113 in coset))

# ---------------------------------------------------------------- rotation curves
radii = (1, 2, 4, 6, 8, 20, 60, 120)
v_vis = [Fraction(120, r) for r in radii]
v_tot = [Fraction(120, r) + 42 for r in radii]
A.check("s68-27", "radii divide 120; v_vis^2 = 120/r; v_tot^2 = 120/r + 42; all >= 42; v_tot^2 decreasing",
        (True, (120, 60, 30, 20, 15, 6, 2, 1), (162, 102, 72, 62, 57, 48, 44, 43), True, True),
        (all(120 % r == 0 for r in radii), tuple(v_vis), tuple(v_tot), all(v >= 42 for v in v_tot),
         all(a > b for a, b in zip(v_tot, v_tot[1:]))))
A.check("s68-28", "values at r = 1, 6, 120: v_vis^2 and v_tot^2; (M_vis + 42 r)/r = 120/r + 42 on the radii",
        ((120, 20, 1), (162, 62, 43), True),
        (tuple(Fraction(120, r) for r in (1, 6, 120)), tuple(Fraction(120, r) + 42 for r in (1, 6, 120)),
         all(Fraction(120 + 42 * r, r) == Fraction(120, r) + 42 for r in radii)))
A.info("s68-28a", "number of divisors of 120 (the page selects 8 of them)",
       sum(1 for d in range(1, 121) if 120 % d == 0))

# ---------------------------------------------------------------- foveal count and xor
x_all = reduce(lambda a, b: a ^ b, range(64))
x_shell = reduce(lambda a, b: a ^ b, (u for u in range(64) if u != 42))
# foveal summary map (definition of section 38.57): a word of K symbols in {0..63} maps to the focus
# summary when it equals the focus word, else to (first divergence depth d, symbol at depth d)
def foveal_count(K, focus=42):
    fw = 0
    for _ in range(K):
        fw = fw * 64 + focus
    seen = set()
    for w in range(64 ** K):
        x = w ^ fw
        if x == 0:
            seen.add(-1)
            continue
        top = (x.bit_length() - 1) // 6        # digit position of the first divergence (from the top)
        seen.add(top * 64 + ((w >> (6 * top)) & 63))
    return len(seen)


A.check("s68-29a", "foveal summaries N(K) by exhaustive enumeration, K = 0..4; 63K + 1",
        ((1, 64, 127, 190, 253), (1, 64, 127, 190, 253)),
        (tuple(foveal_count(K) for K in range(5)), tuple(63 * K + 1 for K in range(5))))
A.check("s68-29", "63*4 + 1; 64^4; 64^4 // 253 (ratio exceeds 66,313); xor of Omega64; xor of Omega64 minus {42}",
        (253, 16777216, 66313, 0, 42), (63 * 4 + 1, 64 ** 4, 64 ** 4 // 253, x_all, x_shell))
A.check("s68-30", "dtau(l) = floor(84/(1+l)), l = 0, 1, 2; surplus dtau(l) - dtau(2)",
        ((84, 42, 28), (56, 14, 0)), (tuple(84 // (1 + l) for l in (0, 1, 2)), tuple(84 // (1 + l) - 28 for l in (0, 1, 2))))
idem = sum(1 for h in WORDS if all(ACT[h][ACT[h][x]] == ACT[h][x] for x in range(64)))
A.check("s68-32", "#idempotent maps T_H o T_H = T_H (checked on all 64 points); 2730 = 0xAAA",
        (125, True), (idem, 2730 == 0xAAA))
A.skip("s68-31", "Planck 2018 parameter values, DESI DR2 significance, ~120 orders of magnitude",
       "literature values; originals not consulted")

A.finish()
