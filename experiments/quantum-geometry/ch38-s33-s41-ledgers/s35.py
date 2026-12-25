"""Replay program for section 38.35 of "Geometric Intuition for Quantum Computing"
(fourfold 4096 closure, 512:1 trace fibres, u64 five-ring register, chair sponge).

Checks the finite exact claims of the section's prose, definition and example
blocks: arithmetic in F_16 = F_2[z]/(z^4+z+1), the Frobenius fixed fields, the
relative and absolute traces and their fibre counts, the 3-bit trace mask H,
the 448/448 and x65 integer identities, the u64 pack/unpack ledger and the
predecessor counts of the register step, the finite label system S_1, and the
splitting of the 56-cell chair skeleton into eight 7-cell chairs.

Run: python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s35.py
"""

import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import product

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# ---------------------------------------------------------------------------
# F_16 = F_2[z]/(z^4+z+1).
# Convention (fixed by the section, "direct monomial encoding" iota_16):
# a nibble m = 8*b3 + 4*b2 + 2*b1 + b0 encodes b3 z^3 + b2 z^2 + b1 z + b0.
# ---------------------------------------------------------------------------
MODULUS = 0b10011  # z^4 + z + 1
ZETA = 0b0010


def gf_mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 0b10000:
            a ^= MODULUS
    return result


def gf_pow(a, n):
    result = 1
    for _ in range(n):
        result = gf_mul(result, a)
    return result


def poly2_mod(a, m):
    """Remainder of a by m in F_2[x] (bit masks)."""
    dm = m.bit_length() - 1
    while a and a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a


def frob_fixed(k):
    """Elements fixed by phi^k, phi(z) = z^2."""
    return [x for x in range(16) if gf_pow(x, 2 ** k) == x]


def tr_16_4(x):
    return x ^ gf_pow(x, 4)


def tr_4_2(w):
    return w ^ gf_pow(w, 2)


def tr_16_2(x):
    return x ^ gf_pow(x, 2) ^ gf_pow(x, 4) ^ gf_pow(x, 8)


def check_field():
    # z^4+z+1 irreducible: no factor of degree 1 or 2 over F_2.
    small = [0b10, 0b11, 0b111]  # x, x+1, x^2+x+1 (all irreducibles of degree <= 2)
    check("§38.35 z^4+z+1 has no irreducible factor of degree <= 2",
          [poly2_mod(MODULUS, f) != 0 for f in small], [True, True, True])
    order = next(n for n in range(1, 16) if gf_pow(ZETA, n) == 1)
    check("§38.35 multiplicative order of zeta is 15 (zeta^15 = 1)", order, 15)
    check("§38.35 zeta^4 = zeta + 1", gf_pow(ZETA, 4), 0b0011)
    check("§38.35 zeta^8 = zeta^2 + 1", gf_pow(ZETA, 8), 0b0101)
    check("§38.35 zeta^6 = zeta^3 + zeta^2", gf_pow(ZETA, 6), 0b1100)
    check("§38.35 zeta^12 = zeta^3 + zeta^2 + zeta + 1", gf_pow(ZETA, 12), 0b1111)
    check("§38.35 zeta^9 = zeta(zeta^2 + 1) = zeta^3 + zeta", gf_pow(ZETA, 9),
          gf_mul(ZETA, 0b0101))
    check("§38.35 zeta^9 mask is zeta^3 + zeta", gf_pow(ZETA, 9), 0b1010)
    check("§38.35 zeta^24 = zeta^9", gf_pow(ZETA, 24), gf_pow(ZETA, 9))
    # Four terms of Tr(zeta^3), summed by hand in the section.
    terms = [gf_pow(ZETA, 3), gf_pow(ZETA, 6), gf_pow(ZETA, 12), gf_pow(ZETA, 24)]
    check("§38.35 terms of Tr(zeta^3) are zeta^3, zeta^3+zeta^2, 1111, zeta^3+zeta",
          terms, [0b1000, 0b1100, 0b1111, 0b1010])


def check_frobenius():
    check("§38.35 Fix(phi^1) = F_2 = {0,1}", frob_fixed(1), [0, 1])
    check("§38.35 Fix(phi^2) = F_4 = masks {0,1,6,7}", frob_fixed(2), [0, 1, 6, 7])
    check("§38.35 Fix(phi^4) = all of F_16", len(frob_fixed(4)), 16)
    check("§38.35 zeta^2 + zeta has mask 6, zeta^2 + zeta + 1 has mask 7",
          (gf_mul(ZETA, ZETA) ^ ZETA, gf_mul(ZETA, ZETA) ^ ZETA ^ 1), (6, 7))
    check("§38.35 phi^4 = id on F_16",
          all(gf_pow(x, 16) == x for x in range(16)), True)
    cubes = [len(frob_fixed(k)) ** 3 for k in (1, 2, 4)]
    check("§38.35 cubed fixed-field sizes [8, 64, 4096]", cubes, [8, 64, 4096])


def check_traces():
    check("§38.35 Tr_16/2 = Tr_4/2 o Tr_16/4 on all 16 elements",
          [tr_4_2(tr_16_4(x)) for x in range(16)], [tr_16_2(x) for x in range(16)])
    check("§38.35 Tr_16/4 image is F_4 = {0,1,6,7}",
          sorted(set(tr_16_4(x) for x in range(16))), [0, 1, 6, 7])
    check("§38.35 Tr_16/4 fibres: 4 preimages each",
          sorted(Counter(tr_16_4(x) for x in range(16)).values()), [4, 4, 4, 4])
    check("§38.35 ker Tr_16/4 = F_4 (4 elements)",
          [x for x in range(16) if tr_16_4(x) == 0], [0, 1, 6, 7])
    check("§38.35 Tr_4/2 on F_4: (0,1,6,7) -> (0,0,1,1)",
          [tr_4_2(w) for w in (0, 1, 6, 7)], [0, 0, 1, 1])
    check("§38.35 Tr_16/2 fibres: 8 preimages each",
          sorted(Counter(tr_16_2(x) for x in range(16)).values()), [8, 8])
    check("§38.35 absolute-trace-0 elements are masks {0..7}",
          [x for x in range(16) if tr_16_2(x) == 0], list(range(8)))
    check("§38.35 absolute-trace-1 elements are masks {8..15}",
          [x for x in range(16) if tr_16_2(x) == 1], list(range(8, 16)))
    # Hand line: Tr(1) = 1+1+1+1 = 0, Tr(zeta) = 0, Tr(zeta^2) = Tr(zeta)^2 = 0, Tr(zeta^3) = 1.
    check("§38.35 Tr_16/2 on basis (1, zeta, zeta^2, zeta^3) = (0, 0, 0, 1)",
          [tr_16_2(x) for x in (1, 2, 4, 8)], [0, 0, 0, 1])
    check("§38.35 Tr_16/2(zeta^2) = Tr_16/2(zeta)^2",
          tr_16_2(4), gf_mul(tr_16_2(2), tr_16_2(2)))
    check("§38.35 Tr_16/2(iota(m)) = bit 3 of m for every nibble",
          [tr_16_2(m) for m in range(16)], [(m >> 3) & 1 for m in range(16)])
    check("§38.35 Tr_16/4 on basis (1, zeta, zeta^2, zeta^3) = masks (0, 1, 1, 7)",
          [tr_16_4(x) for x in (1, 2, 4, 8)], [0, 1, 1, 7])
    span = set()
    for a, b, c, d in product((0, 1), repeat=4):
        span.add((a * 0) ^ (b * 1) ^ (c * 1) ^ (d * 7))
    check("§38.35 F_2-span of (0,1,1,7) is F_4 = {0,1,6,7}", sorted(span), [0, 1, 6, 7])
    check("§38.35 Tr_16/2(z^2) = Tr_16/2(z) for all z",
          [tr_16_2(gf_mul(x, x)) for x in range(16)], [tr_16_2(x) for x in range(16)])


def check_triple_traces():
    nibbles = list(product(range(16), repeat=3))
    fib_abs = Counter(tuple(tr_16_2(h) for h in hs) for hs in nibbles)
    check("§38.35 Tr_16/2^x3 has 8 outputs", len(fib_abs), 8)
    check("§38.35 Tr_16/2^x3 fibres all have 512 elements", set(fib_abs.values()), {512})
    fib_rel = Counter(tuple(tr_16_4(h) for h in hs) for hs in nibbles)
    check("§38.35 Tr_16/4^x3 has 64 outputs", len(fib_rel), 64)
    check("§38.35 Tr_16/4^x3 fibres all have 64 elements", set(fib_rel.values()), {64})
    f4_cubed = list(product((0, 1, 6, 7), repeat=3))
    fib_42 = Counter(tuple(tr_4_2(w) for w in ws) for ws in f4_cubed)
    check("§38.35 Tr_4/2^x3 fibres on F_4^3 all have 8 elements", set(fib_42.values()), {8})
    check("§38.35 two-step fibre product 64 * 8 equals one-step fibre 512",
          64 * 8, fib_abs[(0, 0, 0)])
    check("§38.35 512 * 8 = 4096", 512 * 8, len(nibbles))


def mask_h(c):
    """H_{12->3}(c): sum over the three nibbles of Tr_16/2(iota(h_k)) * 2^k."""
    return sum(tr_16_2((c >> (4 * k)) & 0xF) << k for k in range(3))


def mask_h_bits(c):
    """The section's closed form ((c>>3)&1) + 2((c>>7)&1) + 4((c>>11)&1)."""
    return ((c >> 3) & 1) + 2 * ((c >> 7) & 1) + 4 * ((c >> 11) & 1)


def gf2_rank(vectors):
    rows = list(vectors)
    rank = 0
    for bit in range(16):
        pivot = next((i for i in range(rank, len(rows)) if (rows[i] >> bit) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and (rows[i] >> bit) & 1:
                rows[i] ^= rows[rank]
        rank += 1
    return rank


def check_mask():
    check("§38.35 H closed form equals trace definition for all 4096 words",
          [mask_h(c) for c in range(4096)], [mask_h_bits(c) for c in range(4096)])
    check("§38.35 hex AAA parses to 2730", int("AAA", 16), 2730)
    check("§38.35 hex 555 parses to 1365", int("555", 16), 1365)
    check("§38.35 H(2730) = 7", mask_h(2730), 7)
    check("§38.35 H(1365) = 0", mask_h(1365), 0)
    check("§38.35 H(0x008) = 1", mask_h(0x008), 1)
    check("§38.35 H(0x800) = H(2048) = 4", mask_h(2048), 4)
    triple = tuple(tr_16_2((8 >> (4 * k)) & 0xF) for k in range(3))
    check("§38.35 parity triple of c = 8 is (1,0,0)", triple, (1, 0, 0))
    check("§38.35 Tr_16/2(iota(0xA)) = 1", tr_16_2(0xA), 1)
    # H is F_2-linear on F_2^12: rank 3, kernel dimension 9 (512 states).
    rank = gf2_rank(mask_h(1 << i) for i in range(12))
    check("§38.35 H as F_2-linear map F_2^12 -> F_2^3 has rank 3", rank, 3)
    check("§38.35 kernel of H has dimension 9", 12 - rank, 9)
    check("§38.35 kernel of H has 512 elements",
          sum(1 for c in range(4096) if mask_h(c) == 0), 512)


# B_4 from section 38.33: (b3,b2,b1,b0) -> (b3^b0, b2^b0, b2^b1^b0, b1^b0) = (y3,y2,y1,y0).
def b4(m):
    b3, b2, b1, b0 = (m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1
    y3, y2, y1, y0 = b3 ^ b0, b2 ^ b0, b2 ^ b1 ^ b0, b1 ^ b0
    return 8 * y3 + 4 * y2 + 2 * y1 + y0


def check_b4():
    check("§38.35 B_4 is a bijection on nibbles", sorted(b4(m) for m in range(16)),
          list(range(16)))
    check("§38.35 B_4 maps F_4 = (0,1,6,7) to (0,15,5,10)",
          [b4(m) for m in (0, 1, 6, 7)], [0, 15, 5, 10])
    inverse = {b4(m): m for m in range(16)}
    check("§38.35 B_4^-1(0xA) = 7", inverse[0xA], 7)
    # "then the trace is 0": the trace meant is the absolute trace Tr_16/2 applied
    # to 7 as an element of F_16 (it is 0 for every element of F_4). The relative
    # trace Tr_4/2(7) is 1, so it cannot be the trace meant.
    check("§38.35 Tr_16/2(7) = 0 (absolute trace, the one meant)", tr_16_2(7), 0)
    check("§38.35 Tr_4/2(7) = 1 (so the zero is not Tr_4/2)", tr_4_2(7), 1)


def check_integers():
    check("§38.35 (8+56)^2 = 4096", (8 + 56) ** 2, 4096)
    check("§38.35 64 + 448 + 448 + 3136 = 4096", 64 + 448 + 448 + 3136, 4096)
    check("§38.35 |C_{8->56}| = 8*56 = 448", 8 * 56, 448)
    check("§38.35 |C_{56->8}| = 56*8 = 448", 56 * 8, 448)
    check("§38.35 56*56 = 3136", 56 * 56, 3136)
    check("§38.35 8^3 = 512", 8 ** 3, 512)
    check("§38.35 169 + 343 = 512", 169 + 343, 512)
    check("§38.35 13^2 = 169", 13 ** 2, 169)
    check("§38.35 7^3 = 343", 7 ** 3, 343)
    check("§38.35 8^3 - 7^3 = 169", 8 ** 3 - 7 ** 3, 169)
    check("§38.35 1 + 21 + 42 = 64", 1 + 21 + 42, 64)
    check("§38.35 21 = 111 in base 4", int("111", 4), 21)
    check("§38.35 42 = 222 in base 4", int("222", 4), 42)
    check("§38.35 8^2 + 1 = 65", 8 ** 2 + 1, 65)
    check("§38.35 5 * 13 = 65", 5 * 13, 65)
    check("§38.35 (4096-1)/(64-1) = 65", Fraction(4096 - 1, 64 - 1), 65)
    fib = [0, 1]
    while len(fib) < 10:
        fib.append(fib[-1] + fib[-2])
    check("§38.35 (F_5, F_6, F_7) = (5, 8, 13)", (fib[5], fib[6], fib[7]), (5, 8, 13))
    check("§38.35 Cassini n=5: F_5 F_7 - F_6^2 = +1", fib[5] * fib[7] - fib[6] ** 2, 1)
    check("§38.35 21 * 65 = 1365", 21 * 65, 1365)
    check("§38.35 42 * 65 = 2730", 42 * 65, 2730)
    check("§38.35 1 + 1365 + 2730 = 4096", 1 + 1365 + 2730, 4096)
    check("§38.35 1 + 65*(21+42) = 4096", 1 + 65 * (21 + 42), 4096)
    check("§38.35 21 + 42 = 64 - 1", 21 + 42, 64 - 1)
    check("§38.35 5*12 + 4 = 64", 5 * 12 + 4, 64)
    check("§38.35 24 + 24 + 8 = 56", 24 + 24 + 8, 56)
    check("§38.35 three circles of four 90-degree arcs give 12 arcs", 3 * 4, 12)
    check("§38.35 10 + 6 = 16 and 8 + 8 = 16", (10 + 6, 8 + 8), (16, 16))
    check("§38.35 F_2-dimensions of F_16^3, F_4^3, F_2^3 are 12, 6, 3",
          tuple(3 * (n.bit_length() - 1) for n in (16, 4, 2)), (12, 6, 3))


def check_flux():
    # Sample, not a proof: random symmetric rational weights with a fixed seed.
    # For each sample the D->Q and Q->D cut fluxes under p = 1/64 must agree.
    rng = random.Random(3835)
    core = range(8)
    shell = range(8, 64)
    p = Fraction(1, 64)
    agree = 0
    samples = 20
    for _ in range(samples):
        w = {}
        for a in range(64):
            for b in range(a, 64):
                w[(a, b)] = w[(b, a)] = Fraction(rng.randint(0, 1000), rng.randint(1, 97))
        out_flux = sum(p * w[(a, b)] for a in core for b in shell)
        in_flux = sum(p * w[(b, a)] for b in shell for a in core)
        if out_flux == in_flux:
            agree += 1
    check("§38.35 zero net cut flux, symmetric weights, uniform p (20 samples)",
          agree, samples)
    check("§38.35 cut has 448 ordered pairs each way",
          (len(list(product(core, shell))), len(list(product(shell, core)))), (448, 448))


# ---------------------------------------------------------------------------
# u64 register. Bit layout: ring r_i in bits [12i, 12i+11], i = 0..4; frame h in bits [60..63].
# ---------------------------------------------------------------------------
def pack64(rings, h):
    word = h << 60
    for i, r in enumerate(rings):
        word |= r << (12 * i)
    return word


def unpack64(word):
    rings = tuple((word >> (12 * i)) & 0xFFF for i in range(5))
    return rings, (word >> 60) & 0xF


def step(rings, h, r_new):
    return (r_new,) + rings[:4], h ^ mask_h(rings[4])


def check_register():
    w1 = pack64((0, 1, 1365, 2730, 4095), 10)
    check("§38.35 pack(0,1,1365,2730,4095;10) = 0xAFFFAAA555001000", w1, 0xAFFFAAA555001000)
    check("§38.35 pack(4095 x5; 15) = 0xFFFFFFFFFFFFFFFF", pack64((4095,) * 5, 15),
          0xFFFFFFFFFFFFFFFF)
    check("§38.35 unpack restores (0,1,1365,2730,4095;10)", unpack64(w1),
          ((0, 1, 1365, 2730, 4095), 10))
    check("§38.35 unpack restores (4095 x5; 15)", unpack64(0xFFFFFFFFFFFFFFFF),
          ((4095,) * 5, 15))
    # Bijection: the six bit fields are pairwise disjoint and cover bits 0..63.
    fields = [0xFFF << (12 * i) for i in range(5)] + [0xF << 60]
    disjoint = all(fields[i] & fields[j] == 0
                   for i in range(6) for j in range(i + 1, 6))
    check("§38.35 register bit fields are pairwise disjoint", disjoint, True)
    union = 0
    for f in fields:
        union |= f
    check("§38.35 register bit fields cover all 64 bits", union, 2 ** 64 - 1)
    # Round trip on every single-field value (fields are independent).
    ok = True
    for i in range(5):
        for r in range(4096):
            rings = [0] * 5
            rings[i] = r
            if unpack64(pack64(tuple(rings), 0)) != (tuple(rings), 0):
                ok = False
    for h in range(16):
        if unpack64(pack64((0,) * 5, h)) != ((0,) * 5, h):
            ok = False
    check("§38.35 unpack o pack = id on every single-field value", ok, True)
    # Worked steps on the frame h = 10.
    check("§38.35 step with r_4 = 0x008 turns h = 10 into 11",
          step((0, 0, 0, 0, 0x008), 10, 0)[1], 11)
    check("§38.35 step with r_4 = 0x800 turns h = 10 into 14",
          step((0, 0, 0, 0, 0x800), 10, 0)[1], 14)
    # Predecessor counts, exhaustive over r_4 and h for fixed r_0..r_3 and r_new.
    rings0 = (5, 6, 7, 8)
    r_new = 99
    free = Counter()
    for r4 in range(4096):
        for h in range(16):
            free[step(rings0 + (r4,), h, r_new)] += 1
    check("§38.35 free old frame: 16 reachable words", len(free), 16)
    check("§38.35 free old frame: each reachable word has 4096 predecessors",
          set(free.values()), {4096})
    sizes = set()
    compatible = True
    bit3_kept = True
    reach = set()
    for h in range(16):
        fixed = Counter(step(rings0 + (r4,), h, r_new) for r4 in range(4096))
        sizes |= set(fixed.values())
        reach.add(len(fixed))
        for (_, hp) in fixed:
            if (h ^ hp) >= 8:
                compatible = False
            if (h >> 3) != (hp >> 3):
                bit3_kept = False
    check("§38.35 fixed old frame: each reachable word has 512 predecessors", sizes, {512})
    check("§38.35 fixed old frame: 8 reachable new frames", reach, {8})
    check("§38.35 fixed old frame: reachable h' satisfy (h xor h') < 8", compatible, True)
    check("§38.35 step keeps bit 3 of the frame", bit3_kept, True)


# ---------------------------------------------------------------------------
# Finite label system S_1 = (T, B, Pi_16->4, Pi_4->2).
# Base-4 digits are written as integers 0..3 (0_4, 1_4, 2_4, 3_4).
# ---------------------------------------------------------------------------
IOTA4 = {0: 0, 1: 3, 6: 1, 7: 2}  # F_4 mask -> base-4 digit


def beta16(u, v):
    return 4 * u + v  # iota_16(4u + v) under the direct monomial encoding


def pi_16_4(t):
    return tuple(IOTA4[tr_16_4(beta16(u, v))] for (u, v) in t)


def pi_4_2(q):
    return tuple(1 if d in (1, 2) else 0 for d in q)


def check_label_system():
    vertices = list(product(range(4), repeat=2))
    check("§38.35 V(K_16) has 16 vertices", len(vertices), 16)
    check("§38.35 beta_16 is a bijection onto the 16 masks",
          sorted(beta16(u, v) for (u, v) in vertices), list(range(16)))
    check("§38.35 beta_16(2,0) = mask 8 = zeta^3", beta16(2, 0), gf_pow(ZETA, 3))
    check("§38.35 Tr_16/4(beta_16(2,0)) = 7", tr_16_4(beta16(2, 0)), 7)
    check("§38.35 iota_4(7) = 2_4", IOTA4[tr_16_4(beta16(2, 0))], 2)
    check("§38.35 Tr_16/2(beta_16(2,0)) = 1", tr_16_2(beta16(2, 0)), 1)
    throat = list(product(vertices, repeat=3))
    check("§38.35 |T| = 4096", len(throat), 4096)
    cells = Counter()
    octants = Counter()
    composite_ok = True
    for t in throat:
        q = pi_16_4(t)
        cells[q] += 1
        octants[pi_4_2(q)] += 1
        if pi_4_2(q) != tuple(tr_16_2(beta16(u, v)) for (u, v) in t):
            composite_ok = False
    check("§38.35 Pi_4->2 o Pi_16->4 = (Tr_16/2 o beta_16)^x3", composite_ok, True)
    check("§38.35 Pi_16->4 is onto the 64 base cells", len(cells), 64)
    check("§38.35 each base cell carries 64 throat points", set(cells.values()), {64})
    check("§38.35 each mother octant receives 512 throat points",
          sorted(octants.values()), [512] * 8)
    base = list(product(range(4), repeat=3))
    core = set(product((0, 3), repeat=3))
    check("§38.35 |B_core| = 8", len(core), 8)
    check("§38.35 |B_chair| = 56", len(base) - len(core), 56)
    per_octant = Counter((pi_4_2(q), q in core) for q in base)
    check("§38.35 octant 000 gets 8 core cells", per_octant[((0, 0, 0), True)], 8)
    check("§38.35 octant 000 gets 0 shell cells", per_octant[((0, 0, 0), False)], 0)
    nonzero = [v for v in product((0, 1), repeat=3) if v != (0, 0, 0)]
    check("§38.35 each nonzero octant gets 0 core cells",
          [per_octant[(v, True)] for v in nonzero], [0] * 7)
    check("§38.35 each nonzero octant gets 8 shell cells",
          [per_octant[(v, False)] for v in nonzero], [8] * 7)
    check("§38.35 shell cells in nonzero octants total 7*8 = 56",
          sum(per_octant[(v, False)] for v in nonzero), 56)
    shell_points = sum(octants[v] for v in nonzero)
    check("§38.35 shell throat points total 7*512 = 3584", shell_points, 3584)
    # Single-axis relabelling {0_4,3_4,1_4,2_4} -> {2,3,0,1}.
    relabel = {0: 2, 3: 3, 1: 0, 2: 1}
    image = set(tuple(relabel[d] for d in q) for q in base if q not in core)
    skeleton = set(base) - set(product((2, 3), repeat=3))
    check("§38.35 relabelled B_chair = [0,4)^3 minus [2,4)^3", image, skeleton)
    # Bitwise complement sends the 7 nonzero octants onto C_3 = {0,1}^3 minus (1,1,1).
    c3 = set(product((0, 1), repeat=3)) - {(1, 1, 1)}
    check("§38.35 complement of the nonzero octants is C_3",
          set(tuple(1 - x for x in v) for v in nonzero), c3)


# ---------------------------------------------------------------------------
# Chair skeleton: the 56-cell set [0,4)^3 minus [2,4)^3 splits into one central
# 7-cell chair plus seven outer 7-cell chairs. Pieces are unit 2x2x2 cubes minus
# one corner (all 8 corner choices = all 24 rotations of C_3 up to the corner).
# ---------------------------------------------------------------------------
def chair_piece(origin, missing):
    ox, oy, oz = origin
    return frozenset((ox + a, oy + b, oz + c)
                     for a, b, c in product((0, 1), repeat=3) if (a, b, c) != missing)


def all_tilings(target):
    pieces = []
    for origin in product(range(3), repeat=3):
        for missing in product((0, 1), repeat=3):
            cells = chair_piece(origin, missing)
            if cells <= target:
                pieces.append((origin, missing, cells))
    found = []

    def extend(remaining, used):
        if not remaining:
            found.append(list(used))
            return
        first = min(remaining)
        for piece in pieces:
            if first in piece[2] and piece[2] <= remaining:
                used.append(piece)
                extend(remaining - piece[2], used)
                used.pop()

    extend(target, [])
    return found


def check_chair():
    target = frozenset(product(range(4), repeat=3)) - frozenset(product((2, 3), repeat=3))
    check("§38.35 skeleton [0,4)^3 minus [2,4)^3 has 56 cells", len(target), 56)
    center = frozenset(product((1, 2), repeat=3)) - {(2, 2, 2)}
    outer = []
    for eps in product((0, 1), repeat=3):
        if eps == (1, 1, 1):
            continue
        block = frozenset((2 * eps[0] + a, 2 * eps[1] + b, 2 * eps[2] + c)
                          for a, b, c in product((0, 1), repeat=3))
        outer.append(block - {(1 + eps[0], 1 + eps[1], 1 + eps[2])})
    pieces = [center] + outer
    check("§38.35 split has 1 + 7 = 8 pieces of 7 cells",
          [len(p) for p in pieces], [7] * 8)
    union = frozenset().union(*pieces)
    check("§38.35 the 8 chairs cover the 56-cell skeleton", union, target)
    check("§38.35 the 8 chairs are pairwise disjoint (sizes sum to 56)",
          sum(len(p) for p in pieces), len(union))
    c3 = frozenset(product((0, 1), repeat=3)) - {(1, 1, 1)}

    def is_chair(p):
        xs = [min(c[i] for c in p) for i in range(3)]
        shifted = frozenset((c[0] - xs[0], c[1] - xs[1], c[2] - xs[2]) for c in p)
        cube = frozenset(product((0, 1), repeat=3))
        return shifted <= cube and len(shifted) == 7

    check("§38.35 every piece is a 2x2x2 cube minus one corner (a copy of C_3)",
          [is_chair(p) for p in pieces], [True] * 8)
    check("§38.35 central piece is a translate of C_3",
          frozenset((x - 1, y - 1, z - 1) for (x, y, z) in center), c3)
    # Exhaustive enumeration of chair tilings of the skeleton. The section states
    # the 1 + 7 split; we check that it is among the tilings and that every tiling
    # has exactly one piece meeting the central box {1,2}^3 in 7 cells.
    tilings = all_tilings(target)
    as_sets = [frozenset(p[2] for p in t) for t in tilings]
    check("§38.35 the 1 + 7 split is a chair tiling of the skeleton",
          frozenset(pieces) in as_sets, True)
    check("§38.35 every chair tiling has one central piece in {1,2}^3",
          [sum(1 for p in t if p <= frozenset(product((1, 2), repeat=3))) for t in as_sets],
          [1] * len(as_sets))
    print("info §38.35 number of chair tilings of the 56-cell skeleton: %d" % len(tilings))


def check_jet():
    # Q[eta]/(eta^3): a jet is (a0, a1, a2); product truncated at degree 2.
    def jet_mul(a, b):
        return tuple(sum(Fraction(a[i]) * b[k - i] for i in range(k + 1)) for k in range(3))

    eta = (0, 1, 0)
    eta2 = jet_mul(eta, eta)
    check("§38.35 eta = (0,1,0) is nonzero", eta != (0, 0, 0), True)
    check("§38.35 eta^2 = (0,0,1)", eta2, (0, 0, 1))
    check("§38.35 eta^3 = eta^2 * eta = (0,0,0)", jet_mul(eta2, eta), (0, 0, 0))


def main():
    check_field()
    check_frobenius()
    check_traces()
    check_triple_traces()
    check_mask()
    check_b4()
    check_integers()
    check_flux()
    check_register()
    check_label_system()
    check_chair()
    check_jet()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
