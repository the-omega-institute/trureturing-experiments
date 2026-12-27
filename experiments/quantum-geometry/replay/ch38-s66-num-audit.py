#!/usr/bin/env python3
"""Independent numeric audit of section 38.66 (brute-force projection of the closed
4096 monoid onto the classical 2^3 = 8 island, dark witnesses, Bayes buckets).

All counts are obtained by enumerating the 4096 words H = 64 a + b acting on the
64 states, with integers and fractions only.  Usage:
    python3 ch38-s66-num-audit.py              # normal run
    python3 ch38-s66-num-audit.py --mutate ID  # control: claim ID must turn DIFFERENT
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fractions import Fraction  # noqa: E402
from itertools import combinations  # noqa: E402

from ch38_s65_s68_num_audit_common import (ACT, ArcComplex, Audit, B8, DELTA8, F4_MUL, axis_maps,  # noqa: E402
                               compose, digits, f4_inv, kappa6, percent, rank, split, word)

A = Audit("38.66")
D8 = frozenset(DELTA8)
WORDS = range(4096)

# ---------------------------------------------------------------- Delta8 inside Omega64
A.check("s66-01", "Delta8 = {x : every base-4 digit in {0, 3}}", (0, 3, 12, 15, 48, 51, 60, 63), DELTA8)
A.check("s66-02", "|Delta8| / 64 and its percentage", (Fraction(1, 8), "12.5"),
        (Fraction(len(D8), 64), percent(Fraction(len(D8), 64), 1)))
comp = frozenset(x for x in range(64) if any(d in (1, 2) for d in digits(x)))
A.check("s66-03", "complement = {x : some digit in {1, 2}}; share; percentage",
        (True, Fraction(7, 8), "87.5"),
        (comp == frozenset(range(64)) - D8, Fraction(len(comp), 64), percent(Fraction(len(comp), 64), 1)))
A.check("s66-04", "42 in Delta8; 21 in Delta8; 63 in Delta8", (False, False, True), (42 in D8, 21 in D8, 63 in D8))
A.check("s66-05", "digits of 42 and 21; kappa6(42)", ((2, 2, 2), (1, 1, 1), 42), (digits(42), digits(21), kappa6(42)))
# Reading of 'isomorphic complement': Delta8 and a forbidden Chair7 corner set are both
# 3-dimensional affine subspaces of F2^6, hence related by an affine automorphism.
corner = frozenset(w for w in range(64) if (w & 1, (w >> 1) & 1, (w >> 2) & 1) == (1, 0, 1))
is_subspace = all((x ^ y) in D8 for x in D8 for y in D8)
corner_coset = all((x ^ y ^ min(corner)) in corner for x in corner for y in corner)
A.check("s66-06", "complements of Delta8 and of a Chair7 corner: sizes; both are 3-dim affine subspaces of F2^6",
        (56, 56, True), (64 - len(D8), 64 - len(corner), is_subspace and corner_coset and len(corner) == 8))
A.check("s66-07", "{0,3} is closed under xor; Delta8 = {x : g_k = p_k on every axis}",
        (True, True), (all((s ^ t) in (0, 3) for s in (0, 3) for t in (0, 3)),
                       D8 == frozenset(x for x in range(64) if all((d >> 1) == (d & 1) for d in digits(x)))))

# ---------------------------------------------------------------- classical closure
keep = [(a, b) for a in range(4) for b in range(4)
        if all(F4_MUL[a][x] ^ b in (0, 3) for x in (0, 3))]
A.check("s66-08", "per-axis maps keeping {0,3}; products a*3 for a = 0..3",
        (((0, 0), (0, 3), (1, 0), (1, 3)), (0, 3, 1, 2)), (tuple(keep), tuple(F4_MUL[a][3] for a in range(4))))
M_cl = [h for h in WORDS if all(ACT[h][x] in D8 for x in DELTA8)]
A.check("s66-09", "|M_cl| = #{H : T_H(Delta8) in Delta8}; share; percentage",
        (64, Fraction(1, 64), "1.5625"), (len(M_cl), Fraction(len(M_cl), 4096), percent(Fraction(len(M_cl), 4096), 4)))
A.check("s66-10", "B8 = {64 a : a_k in {0,1}}; share; percentage; Delta8 words all of rank 0",
        ((0, 64, 256, 320, 1024, 1088, 1280, 1344), Fraction(1, 512), "0.1953", True),
        (B8, Fraction(len(B8), 4096), percent(Fraction(len(B8), 4096), 4), all(rank(x) == 0 for x in DELTA8)))
A.check("s66-11", "|M4096 - M_cl|; share; percentage; 96 x 42",
        (4032, Fraction(63, 64), "98.4375", 4032),
        (4096 - len(M_cl), Fraction(4096 - len(M_cl), 4096), percent(Fraction(4096 - len(M_cl), 4096), 4), 96 * 42))

# ---------------------------------------------------------------- idempotents and kernels
E125 = [h for h in WORDS if compose(h, h) == h]
per_axis_idem = [(a, b) for a in range(4) for b in range(4)
                 if (F4_MUL[a][a], F4_MUL[a][b] ^ b) == (a, b)]
A.check("s66-12", "#{H : H*H = H}; per-axis idempotent maps; share in percent",
        (125, 5, "3.0518"), (len(E125), len(per_axis_idem), percent(Fraction(len(E125), 4096), 4)))
inter = set(E125) & set(M_cl)
A.check("s66-13", "|E125 n M_cl|; M_cl in E125; E125 in M_cl", (27, False, False),
        (len(inter), set(M_cl) <= set(E125), set(E125) <= set(M_cl)))
for third in ("XZ", "ZX"):
    cx = ArcComplex(third)
    grads = frozenset(cx.d0(f) for f in range(64))
    ker_sph = frozenset(a for a in WORDS if cx.d1(a) == 0)
    ker_wh = frozenset(a for a in WORDS if cx.d1_wh(a) == 0)
    img_d1 = len({cx.d1(a) for a in WORDS})
    img_wh = len({cx.d1_wh(a) for a in WORDS})
    tag = "" if third == "XZ" else " [ZX reading]"
    if third == "XZ":
        A.check("s66-14", "sphere: (|C0|, |C1|, |C2|) = (2^6, 2^12, 2^#faces); ker d1 = im d0; |ker d1|; "
                "2^(6-1); share; percentage",
                ((64, 4096, 256), True, 32, 32, Fraction(1, 128), "0.78125"),
                ((2 ** len(cx.pole_index), 2 ** len(cx.arcs), 2 ** len(cx.face_keys)), ker_sph == grads,
                 len(ker_sph), 2 ** (6 - 1), Fraction(len(ker_sph), 4096), percent(Fraction(len(ker_sph), 4096), 5)))
        A.info("s66-14a", "sphere: |im d1| inside C2 (not stated on the page)", img_d1)
        A.check("s66-15", "wormhole: |C2_wh| = 2^#kept faces; |ker d1_wh|; share; percentage; #gradients; "
                "#non-gradients; 2113 non-gradient cocycle; coset 2113 + im d0 = non-gradients; "
                "|ker d1_wh| / |im d0| = |H1_wh|",
                (64, 64, Fraction(1, 64), "1.5625", 32, 32, True, True, 2),
                (2 ** len(cx.wh_keys), len(ker_wh), Fraction(len(ker_wh), 4096), percent(Fraction(len(ker_wh), 4096), 4),
                 len(ker_wh & grads), len(ker_wh - grads), 2113 in ker_wh - grads,
                 frozenset(2113 ^ g for g in grads) == ker_wh - grads, len(ker_wh) // len(grads)))
        A.info("s66-15a", "wormhole: |im d1_wh| inside C2_wh (not stated on the page)", img_wh)
    else:
        A.info("s66-15z", "ZX reading: |ker d1|, |ker d1_wh|, 2113 a non-gradient cocycle, 577 a non-gradient cocycle",
               (len(ker_sph), len(ker_wh), 2113 in ker_wh - grads, 577 in ker_wh - grads))
A.check("s66-16", "non-idempotent %, outside M_cl %, curl != 0 on sphere %, curl != 0 on wormhole %",
        ("96.95", "98.44", "99.22", "98.44"),
        (percent(Fraction(4096 - 125, 4096), 2), percent(Fraction(4032, 4096), 2),
         percent(Fraction(4096 - 32, 4096), 2), percent(Fraction(4096 - 64, 4096), 2)))

# ---------------------------------------------------------------- fixed-point solvability


def axis_fixed(a, b):
    return tuple(x for x in range(4) if F4_MUL[a][x] ^ b == x)


solv_axis = [(a, b) for a in range(4) for b in range(4) if axis_fixed(a, b)]
unsolv_axis = [(a, b) for a in range(4) for b in range(4) if not axis_fixed(a, b)]
unique_formula = all(axis_fixed(a, b) == (F4_MUL[f4_inv(a ^ 1)][b],) for a in (0, 2, 3) for b in range(4))
A.check("s66-17", "per axis: #solvable maps; unsolvable maps; unique fixed point (a+1)^-1 b for a in {0,2,3}",
        (13, ((1, 1), (1, 2), (1, 3)), True), (len(solv_axis), tuple(unsolv_axis), unique_formula))
S_gl = frozenset(h for h in WORDS if any(ACT[h][x] == x for x in range(64)))
S_cl = frozenset(h for h in WORDS if any(ACT[h][x] == x for x in DELTA8))
A.check("s66-18", "N_global = #{H : exists x, H*x = x}; 13^3; percentage", (2197, 2197, "53.6377"),
        (len(S_gl), 13 ** 3, percent(Fraction(len(S_gl), 4096), 4)))
A.check("s66-19", "N_unsat; percentage", (1899, "46.3623"),
        (4096 - len(S_gl), percent(Fraction(4096 - len(S_gl), 4096), 4)))


def q_rank(rows):
    rows = [[Fraction(v) for v in r] for r in rows]
    rk, col, ncol = 0, 0, len(rows[0])
    while rk < len(rows) and col < ncol:
        piv = next((i for i in range(rk, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            col += 1
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col] / rows[rk][col]
                rows[i] = [u - f * v for u, v in zip(rows[i], rows[rk])]
        rk, col = rk + 1, col + 1
    return rk


axis_matrices = [[int(F4_MUL[a][x] ^ b == y) for x in range(4) for y in range(4)]
                 for a in range(4) for b in range(4)]
rk = q_rank(axis_matrices)
A.check("s66-20", "rank over Q of the 16 per-axis 0/1 matrices; 16 - 3; span dimension rk^3; kernel 4096 - rk^3",
        (13, 13, 2197, 1899), (rk, 16 - 3, rk ** 3, 4096 - rk ** 3))
fix0 = tuple((a, b) for a in range(4) for b in range(4) if 0 in axis_fixed(a, b))
fix3 = tuple((a, b) for a in range(4) for b in range(4) if 3 in axis_fixed(a, b))
A.check("s66-21", "per axis: maps fixing 0; maps fixing 3; intersection; union size",
        (((0, 0), (1, 0), (2, 0), (3, 0)), ((0, 3), (1, 0), (2, 2), (3, 1)), frozenset({(1, 0)}), 7),
        (fix0, tuple(sorted(fix3)), frozenset(fix0) & frozenset(fix3), len(set(fix0) | set(fix3))))
A.check("s66-22", "N_classical = #{H : exists x in Delta8, H*x = x}; 7^3; percentage", (343, 343, "8.3740"),
        (len(S_cl), 7 ** 3, percent(Fraction(len(S_cl), 4096), 4)))
fp = lambda h: tuple(x for x in range(64) if ACT[h][x] == x)  # noqa: E731
A.check("s66-23", "2730 = 0xAAA; (a, b) of 2730; per-axis maps; fixed points of 2730; 2730*63",
        (2730, (42, 42), ((2, 2), (2, 2), (2, 2)), (63,), 63),
        (0xAAA, split(2730), axis_maps(2730), fp(2730), ACT[2730][63]))
A.check("s66-24", "|S_cl| / |S_gl|; (7/13)^3; percentage", (Fraction(343, 2197), Fraction(343, 2197), "15.6122"),
        (Fraction(len(S_cl), len(S_gl)), Fraction(7, 13) ** 3, percent(Fraction(len(S_cl), len(S_gl)), 4)))
S_dark = S_gl - S_cl
A.check("s66-25", "N_dark = |S_gl - S_cl|; share of S_gl in percent", (1854, "84.3878"),
        (len(S_dark), percent(Fraction(len(S_dark), len(S_gl)), 4)))
A.check("s66-26", "N_dark / 4096 in percent", "45.2637", percent(Fraction(len(S_dark), 4096), 4))
six = tuple(m for m in solv_axis if m not in set(fix0) | set(fix3))
six_fp = all(len(axis_fixed(*m)) == 1 and axis_fixed(*m)[0] in (1, 2) for m in six)
dark_char = S_dark == frozenset(h for h in S_gl if any(m in six for m in axis_maps(h)))
A.check("s66-27", "13 - 7 non-diagonal solvable maps; each has a unique fixed point in {1,2}; "
        "S_dark = solvable words with some axis in this set",
        (((0, 1), (0, 2), (2, 1), (2, 3), (3, 2), (3, 3)), True, True), (six, six_fp, dark_char))
f, n, p = [], 2730, 2
while n > 1:
    while n % p == 0:
        f.append(p)
        n //= p
    p += 1
A.check("s66-28", "prime factors of 2730", (2, 3, 5, 7, 13), tuple(f))
A.check("s66-29", "42 and 2709: (a, b); per-axis maps; rank of 2709; 2709 invertible; fixed points; 42*42; 2709*42",
        ((0, 42), (42, 21), ((0, 2),) * 3, ((2, 1),) * 3, 3, True, (42,), (42,), 42, 42),
        (split(42), split(2709), axis_maps(42), axis_maps(2709), rank(2709),
         len(set(ACT[2709])) == 64, fp(42), fp(2709), ACT[42][42], ACT[2709][42]))
agree = sum(1 for h in WORDS if (h in S_cl) == (h in S_gl))
false_pos = sum(1 for h in WORDS if h in S_cl and h not in S_gl)
false_neg = sum(1 for h in WORDS if h in S_gl and h not in S_cl)
A.check("s66-30", "direct agreement count; ratio; percent (4 and 2 places); false positives; false negatives",
        (2242, Fraction(1121, 2048), "54.7363", "54.74", 0, 1854),
        (agree, Fraction(agree, 4096), percent(Fraction(agree, 4096), 4), percent(Fraction(agree, 4096), 2),
         false_pos, false_neg))

# ---------------------------------------------------------------- 512 : 1 bucket projections
SOLV = [h in S_gl for h in WORDS]


def bucket_counts(bits):
    counts = [0] * 8
    for h in WORDS:
        if SOLV[h]:
            u = sum(((h >> bt) & 1) << i for i, bt in enumerate(bits))
            counts[u] += 1
    return counts


def bayes(bits):
    size = 4096 >> len(bits)
    return sum(max(c, size - c) for c in bucket_counts(bits))


unsolv_bits = all(((a >> 1) & 1, a & 1) == (0, 1) for (a, b) in unsolv_axis)
split_hi = (sum(1 for (a, b) in unsolv_axis if (b >> 1) & 1 == 0), sum(1 for (a, b) in unsolv_axis if (b >> 1) & 1))
split_lo = (sum(1 for (a, b) in unsolv_axis if b & 1 == 0), sum(1 for (a, b) in unsolv_axis if b & 1))
A.check("s66-31", "words per bucket; unsolvable translations have (a_k1, a_k0) = (0, 1); "
        "their split by b_k1 and by b_k0", (512, True, (1, 2), (1, 2)), (4096 // 8, unsolv_bits, split_hi, split_lo))
OFF, PH = (1, 3, 5), (7, 9, 11)
s_off = bucket_counts(OFF)
wt = lambda u: bin(u).count("1")  # noqa: E731
A.check("s66-32", "offset buckets (bits 1,3,5): solvable counts; equal 7^(3-wt) 6^wt; sum",
        ((343, 294, 294, 252, 294, 252, 252, 216), True, 2197),
        (tuple(s_off), all(s_off[u] == 7 ** (3 - wt(u)) * 6 ** wt(u) for u in range(8)), sum(s_off)))
n_off = bayes(OFF)
A.check("s66-33", "Bayes score of offset buckets; 343 + 3*294 + 3*260 + 296; percent (4 and 2 places)",
        (2301, 2301, "56.1768", "56.18"),
        (n_off, 343 + 3 * 294 + 3 * 260 + 296, percent(Fraction(n_off, 4096), 4), percent(Fraction(n_off, 4096), 2)))
A.check("s66-34", "offset Bayes error count and percent", (1795, "43.8232"),
        (4096 - n_off, percent(Fraction(4096 - n_off, 4096), 4)))
A.check("s66-35", "weight-2 offset buckets; their (solvable, unsolvable) split",
        ((3, 5, 6), frozenset({(252, 260)})),
        (tuple(u for u in range(8) if wt(u) == 2), frozenset((s_off[u], 512 - s_off[u]) for u in range(8) if wt(u) == 2)))
per_axis_hi_b = (Fraction(sum(1 for a in range(4) for b in (0, 1) if axis_fixed(a, b)), 8),
                 Fraction(sum(1 for a in range(4) for b in (2, 3) if axis_fixed(a, b)), 8))
A.check("s66-36", "mask of bits 1,3,5; per-axis solvable share for b_k1 = 0 and b_k1 = 1",
        (0x02A, (Fraction(7, 8), Fraction(6, 8))), (sum(1 << b for b in OFF), per_axis_hi_b))
s_ph = bucket_counts(PH)
A.check("s66-37", "phase buckets (bits 7,9,11): solvable counts; equal 5^(3-wt) 8^wt; sum",
        ((125, 200, 200, 320, 200, 320, 320, 512), True, 2197),
        (tuple(s_ph), all(s_ph[v] == 5 ** (3 - wt(v)) * 8 ** wt(v) for v in range(8)), sum(s_ph)))
n_ph = bayes(PH)
A.check("s66-38", "Bayes score of phase buckets; 387 + 3*312 + 3*320 + 512; percent (4 and 2 places)",
        (2795, 2795, "68.2373", "68.24"),
        (n_ph, 387 + 3 * 312 + 3 * 320 + 512, percent(Fraction(n_ph, 4096), 4), percent(Fraction(n_ph, 4096), 2)))
per_axis_hi_a = (Fraction(sum(1 for a in (0, 1) for b in range(4) if axis_fixed(a, b)), 8),
                 Fraction(sum(1 for a in (2, 3) for b in range(4) if axis_fixed(a, b)), 8))
A.check("s66-39", "mask of bits 7,9,11; per-axis share a_k1 = 0 / 1; bucket v = 0; bucket v = 7; v = 7 percent",
        (0xA80, (Fraction(5, 8), Fraction(8, 8)), Fraction(125, 512), Fraction(512, 512), "100"),
        (sum(1 << b for b in PH), per_axis_hi_a, Fraction(s_ph[0], 512), Fraction(s_ph[7], 512),
         percent(Fraction(s_ph[7], 512), 0)))
A.check("s66-40", "phase Bayes error count; percent (4 and 2 places)", (1301, "31.7627", "31.76"),
        (4096 - n_ph, percent(Fraction(4096 - n_ph, 4096), 4), percent(Fraction(4096 - n_ph, 4096), 2)))
axis_bits = [(k * 2, k * 2 + 1, 6 + k * 2, 7 + k * 2) for k in range(3)]  # b_k0, b_k1, a_k0, a_k1
per_axis_masks = [(x, y, z) for x in axis_bits[0] for y in axis_bits[1] for z in axis_bits[2]]
scores64 = {m: bayes(m) for m in per_axis_masks}
top = frozenset(m for m, s in scores64.items() if s == max(scores64.values()))
pure_mult = frozenset((x, y, z) for x in (6, 7) for y in (8, 9) for z in (10, 11))
A.check("s66-41", "one-bit-per-axis masks: count; distinct scores; maximisers = the 8 pure multiplier masks; "
        "bits 7,9,11 and 6,8,10 among them",
        (64, (2301, 2555, 2635, 2795), True, True),
        (len(per_axis_masks), tuple(sorted(set(scores64.values()))), top == pure_mult,
         (7, 9, 11) in top and (6, 8, 10) in top))
mult_bits = {6, 7, 8, 9, 10, 11}
by_m = {}
for m, s in scores64.items():
    by_m.setdefault(sum(1 for bt in m if bt in mult_bits), set()).add(s)
A.info("s66-41a", "one-bit-per-axis score as a function of the number of multiplier-type axes", by_m)
all_masks = list(combinations(range(12), 3))
scores220 = {m: bayes(m) for m in all_masks}
mx = max(scores220.values())
maxers = [m for m, s in scores220.items() if s == mx]
axes_used = lambda m: len({bt % 6 // 2 for bt in m})  # noqa: E731
single = [m for m in maxers if axes_used(m) == 1]
double = [m for m in maxers if axes_used(m) == 2]
A.check("s66-42", "all 3-bit masks: count; min; max; percent (4 and 2 places); #maximisers; #single-axis; "
        "#two-axis; 0x0C1 and 0x1C0 maximisers",
        (220, 2301, 2883, "70.3857", "70.39", 30, 6, 24, True),
        (len(all_masks), min(scores220.values()), mx, percent(Fraction(mx, 4096), 4), percent(Fraction(mx, 4096), 2),
         len(maxers), len(single), len(double), (0, 6, 7) in maxers and (6, 7, 8) in maxers))
A.info("s66-42a", "masks attaining the global minimum 2301",
       sorted(sum(1 << bt for bt in m) for m, s in scores220.items() if s == 2301))
A.check("s66-43", "error of the best 3-bit mask: count and percent", (1213, "29.6143"),
        (4096 - mx, percent(Fraction(4096 - mx, 4096), 4)))
A.check("s66-44", "one-bit-per-axis masks: min and max score", (2301, 2795),
        (min(scores64.values()), max(scores64.values())))

# ---------------------------------------------------------------- best equal partition into 8 x 512


def best_partition(total, parts=8, size=512):
    """Exact DP: maximise sum max(s_i, size - s_i) over s_1 + ... + s_parts = total, 0 <= s_i <= size.
    The score of a partition into equal buckets depends only on these counts."""
    neg = -1
    best = [0] + [neg] * total
    for _ in range(parts):
        new = [neg] * (total + 1)
        for t in range(total + 1):
            if best[t] < 0:
                continue
            for s in range(0, min(size, total - t) + 1):
                v = best[t] + max(s, size - s)
                if v > new[t + s]:
                    new[t + s] = v
        best = new
    return best[total]


bp = best_partition(len(S_gl))
A.check("s66-45", "max Bayes score over all partitions into 8 buckets of 512; 2197 = 4*512 + 149", (3947, True),
        (bp, 4 * 512 + 149 == 2197))
A.check("s66-46", "unrestricted classifier (the solvability indicator itself): agreement", Fraction(1),
        Fraction(sum(1 for h in WORDS if SOLV[h] == (h in S_gl)), 4096))
# K = 2 uncoupled product: a pair (H1, H2) acting on (x1, x2) has a fixed point iff both
# factors have one, and a fixed point in Delta8 x Delta8 iff both factors do.  Count the
# pairs by summing over the first factor.
pairs_gl = sum(len(S_gl) for h1 in WORDS if h1 in S_gl)
pairs_cl = sum(len(S_cl) for h1 in WORDS if h1 in S_cl)
A.check("s66-47", "K = 1 visibility; K = 2 product visibility; (7/13)^6; dark complement at K = 2",
        (Fraction(7, 13) ** 3, Fraction(7, 13) ** 6, Fraction(7, 13) ** 6, 1 - Fraction(7, 13) ** 6),
        (Fraction(len(S_cl), len(S_gl)), Fraction(pairs_cl, pairs_gl), Fraction(117649, 4826809),
         1 - Fraction(pairs_cl, pairs_gl)))
A.skip("s66-48", "multicell (12K -> 3K) bounded-depth coarse-graining bound and coupled-lattice asymptotics",
       "asymptotic, marked OPEN on the page")
A.check("s66-49", "number of one-bit-per-axis masks 4^3; number of 3-bit masks C(12,3)", (64, 220),
        (4 ** 3, len(all_masks)))
A.check("s66-50", "word of (0,42); word of (42,21); word of (42,42)", (42, 2709, 2730),
        (word(0, 42), word(42, 21), word(42, 42)))

A.finish()
