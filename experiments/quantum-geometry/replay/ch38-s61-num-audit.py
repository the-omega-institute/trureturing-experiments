"""Independent exact recomputation of the finite claims of Section 38.61.

Integers and fractions only; exhaustive enumeration wherever the claim is finite.
Run: python3 ch38-s61-num-audit.py [--control]
Exit code 2 when a recomputed value differs from the page value.
"""
import os
import sys
from collections import Counter
from fractions import Fraction
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ch38_s60_s64_num_audit_common as C  # noqa: E402

F = Fraction
OMEGA = range(4096)


def fiber(M, m):
    return [h for h in OMEGA if h & M == m]


def prob(M, hstar, E):
    fib = fiber(M, hstar & M)
    return F(sum(1 for h in fib if h in E), len(fib)), len(fib)


def mu_x(d):
    return 2 * d if d < 32 else (2 * d - 64) ^ 3


def mu_poly(d):
    """Multiplication by x in F2[x]/(x^6 + x + 1), computed by polynomial reduction."""
    p = d << 1
    if p >> 6 & 1:
        p ^= 0b1000011  # x^6 + x + 1
    return p


def S42(w):
    return mu_x(w ^ 42) ^ 42


def channels_from_delta(order):
    """Section 38.50 channel k = 42 xor (phase * delta), delta in W_k minus 0.

    W_k = {delta: delta_k in {0,1}, delta_j = w^k * delta_i^2}; order picks (i, j)."""
    sq = [C.F4_MUL[a][a] for a in range(4)]
    omega_pow = [1, 2, 3]  # 1, w, w^2 as F4 codes
    chans = []
    for k in range(3):
        i, j = order(k)
        W = []
        for dk in (0, 1):
            for di in range(4):
                dj = C.F4_MUL[omega_pow[k]][sq[di]]
                v = [0, 0, 0]
                v[k], v[i], v[j] = dk, di, dj
                W.append(tuple(v))
        states = set()
        for v in W:
            if v == (0, 0, 0):
                continue
            for lam in (1, 2, 3):
                dv = tuple(C.F4_MUL[lam][c] for c in v)
                states.add(42 ^ C.from_axes(dv))
        chans.append(frozenset(states))
    return chans


def bitboard_channels():
    masks = [0x33003100009F00FF, 0x00CC02EC37603300, 0xCC33C813C800CC00]
    return [frozenset(w for w in range(64) if (m >> w) & 1) for m in masks]


def continuations_linear(seq, n):
    """Next-state options for a linear map A on F2^6 fitted to n observed states."""
    obs = seq[:n]
    if gf2_in_span(obs[-1], obs[:-1]):
        return 1
    return 64


def continuations_affine(seq, n):
    """Next-state options for an affine map w -> A w + b fitted to n observed states."""
    aug = [(w | (1 << 6)) for w in seq[:n]]
    if gf2_in_span(aug[-1], aug[:-1]):
        return 1
    return 64


def gf2_in_span(v, vecs):
    return C.gf2_rank(list(vecs) + [v]) == C.gf2_rank(list(vecs))


def consistent_linear_fits(seq, n):
    """Exact count of linear maps A on F2^6 with A s_t = s_{t+1} for the n - 1 transitions."""
    rows = seq[:n - 1]
    r = C.gf2_rank(rows)
    # consistency: every linear relation among rows must hold among images
    imgs = seq[1:n]
    paired = [(a | (b << 6)) for a, b in zip(rows, imgs)]
    if C.gf2_rank(paired) != r:
        return 0
    return 2 ** (6 * (6 - r))


def rowwise_counts(seq, n, affine):
    """Second method: enumerate every candidate row of the unknown map, one output bit at a time.
    Returns (number of fitting maps, number of possible next states) after n observed states."""
    width = 7 if affine else 6
    vec = (lambda w: w | (1 << 6)) if affine else (lambda w: w)
    obs = seq[:n]
    maps, nexts = 1, 1
    for i in range(6):
        rows = [r for r in range(2 ** width)
                if all(bin(r & vec(a)).count("1") % 2 == (b >> i) & 1 for a, b in zip(obs[:-1], obs[1:]))]
        maps *= len(rows)
        nexts *= len({bin(r & vec(obs[-1])).count("1") % 2 for r in rows})
    return maps, nexts


def galois_tap_fits(seq, n):
    """Tap vectors c for which d -> 2d (d < 32) else (2d - 64) xor c fits n states."""
    ok = 0
    for c in range(64):
        if all((2 * a if a < 32 else (2 * a - 64) ^ c) == b for a, b in zip(seq[:n - 1], seq[1:n])):
            ok += 1
    return ok


def main(control):
    A = C.Audit("Section 38.61 finite claims", control)

    # C01 fibre law over all 4096 masks
    ok = True
    for M in OMEGA:
        W = bin(M).count("1")
        cnt = Counter(h & M for h in OMEGA)
        ok &= len(cnt) == 2 ** W and all(v == 2 ** (12 - W) for v in cnt.values())
        ok &= all((v.bit_length() - 1) == 12 - W for v in cnt.values())  # S_M = log2 |fibre|
        ok &= all(F(v, v) == 1 for v in cnt.values())  # P_M(Omega | m) = 1
    A.check("38.61-C01 all 4096 masks: |fibre| = 2^(12-W), S_M = 12 - W bits, P_M(Omega|m) = 1",
            True, ok)

    # C02 E42 and the 2730 zoom ladder
    E42 = frozenset(h for h in OMEGA if h & 0x2A == 0x2A)
    ladder, sizes = [], []
    for W in (0, 2, 4, 6, 12):
        p, size = prob(2 ** W - 1, 2730, E42)
        ladder.append(p)
        sizes.append(size)
    A.check("38.61-C02 |E42| = 2^9 = 512", 512, len(E42))
    A.check("38.61-C03 h*=2730: 512/4096, 256/1024, 128/256, 64/64, 1/1",
            ([F(1, 8), F(1, 4), F(1, 2), F(1), F(1)], [4096, 1024, 256, 64, 1]),
            (ladder, sizes))
    numer = [sum(1 for h in fiber(2 ** W - 1, 2730 & (2 ** W - 1)) if h in E42) for W in (0, 2, 4, 6, 12)]
    A.check("38.61-C03b numerators of the 2730 ladder", [512, 256, 128, 64, 1], numer)
    A.check("38.61-C04 entropy ladder 12 -> 10 -> 8 -> 6 -> 0 bits", [12, 10, 8, 6, 0],
            [s.bit_length() - 1 for s in sizes])
    ratios = [F(sizes[i], sizes[i + 1]) for i in range(4)]
    A.check("38.61-C04b fibre shrink factors along 4096 -> 1024 -> 256 -> 64 -> 1 (wording: 'halving')",
            [F(4), F(4), F(4), F(64)], ratios,
            "numbers agree; each step divides by 4 (last by 64), not by 2")
    p0, _ = prob(0, 1365, E42)
    p2, s2 = prob(3, 1365, E42)
    A.check("38.61-C05 h*=1365: W=0 gives 512/4096 = 1/8; W=2 reads m=1 and gives 0/1024",
            (F(1, 8), 1, F(0), 1024), (p0, 1365 & 3, p2, s2))
    collapse = all(len(fiber(0xFFF, h)) == 1 for h in (0, 1365, 2730, 4095))
    full_counts = Counter(h & 0xFFF for h in OMEGA)
    collapse_all = len(full_counts) == 4096 and all(v == 1 for v in full_counts.values())
    A.check("38.61-C06 W = 12: every fibre is a singleton, so every P is 0 or 1", True,
            collapse and collapse_all)

    # C07 two observers on the same state 2730
    pa, sa = prob(0x555, 2730, E42)
    pb, sb = prob(0xAAA, 2730, E42)
    both = [h for h in OMEGA if h & 0x555 == 0 and h & 0xAAA == 0xAAA]
    na = sum(1 for h in fiber(0x555, 0) if h in E42)
    A.check("38.61-C07 M_A=0x555 reads 0: 8/64; M_B=0xAAA reads 0xAAA: 64/64; joint {2730}: 1/1",
            (0, 8, F(1, 8), 0xAAA, F(1), [2730], F(1)),
            (2730 & 0x555, na, pa, 2730 & 0xAAA, pb, both, F(1 if 2730 in E42 else 0, len(both))))
    A.check("38.61-C07b observed bit sets of 0x555 and 0xAAA",
            ([0, 2, 4, 6, 8, 10], [1, 3, 5, 7, 9, 11]),
            ([k for k in range(12) if 0x555 >> k & 1], [k for k in range(12) if 0xAAA >> k & 1]))

    # C08 Bayes slice on Omega64
    Hodd = frozenset(w for w in range(64) if w & 1)
    D = frozenset(w for w in range(64) if w < 56)
    HD = Hodd & D
    A.check("38.61-C08 |H_odd| = 32 (0xAAAAAAAAAAAAAAAA), |D| = 56 (0x00FFFFFFFFFFFFFF), |H&D| = 28 (0x00AAAAAAAAAAAAAA)",
            (32, "0xAAAAAAAAAAAAAAAA", 56, "0x00FFFFFFFFFFFFFF", 28, "0x00AAAAAAAAAAAAAA"),
            (len(Hodd), C.hex64(C.mask_of(Hodd)), len(D), C.hex64(C.mask_of(D)),
             len(HD), C.hex64(C.mask_of(HD))))
    lhs = F(len(HD), len(D)) * F(len(D), 64)
    rhs = F(len(HD), len(Hodd)) * F(len(Hodd), 64)
    A.check("38.61-C09 (28/56)(56/64) = 7/16 = (28/32)(32/64)", (F(7, 16), F(7, 16)), (lhs, rhs))
    A.check("38.61-C10 28 x 56 x 32 = 50176", 50176, len(HD) * len(D) * len(Hodd))

    # C11 the Galois step S42
    A.check("38.61-C11a mu_x equals multiplication by x mod x^6 + x + 1", True,
            all(mu_x(d) == mu_poly(d) for d in range(64)))
    order_x, d = 1, mu_x(1)
    while d != 1:
        d = mu_x(d)
        order_x += 1
    A.check("38.61-C11b x has multiplicative order 63 (x^6 + x + 1 primitive)", 63, order_x)
    fixed = frozenset(w for w in range(64) if S42(w) == w)
    A.check("38.61-C12 Fix(S42) on {0..63}", frozenset({42}), fixed)
    orbit = [0]
    while True:
        nxt = S42(orbit[-1])
        if nxt == 0:
            break
        orbit.append(nxt)
    A.check("38.61-C13 orbit of 0: starts 0, 61, 4, 53; last state 63; period 63; covers all 63 non-42 states",
            ([0, 61, 4, 53], 63, 63, True),
            (orbit[:4], orbit[-1], len(orbit), frozenset(orbit) == frozenset(range(64)) - {42}))
    every_start = True
    for w0 in range(64):
        if w0 == 42:
            continue
        seen = []
        w = w0
        for _ in range(63):
            seen.append(w)
            w = S42(w)
        every_start &= sorted(seen) == sorted(set(range(64)) - {42}) and w == w0
    A.check("38.61-C14 for every w0 != 42 the 63 visited states are Omega64 minus {42} (time average identity)",
            True, every_start)

    def freq(E):
        return F(sum(1 for w in orbit if w in E), 63)

    Delta8 = frozenset({0, 3, 12, 15, 48, 51, 60, 63})
    Ejump = frozenset(range(64)) - Delta8 - {42}
    body = frozenset(w for w in range(64) if (0x33FF33FFFFFFFFFF >> w) & 1)
    window = frozenset(w for w in range(64) if (0xCC00CC0000000000 >> w) & 1)
    cube = frozenset(C.from_axes((x, y, z)) for x in (2, 3) for y in (2, 3) for z in (2, 3))
    A.check("38.61-C15 time frequencies: odd 32/63; w<56 55/63; E_jump 55/63; Chair44 56/63 = 8/9",
            (F(32, 63), F(55, 63), F(55, 63), F(56, 63), F(8, 9)),
            (freq(Hodd), freq(D), freq(Ejump), freq(body), F(56, 63)))
    A.check("38.61-C15b Chair44 mask has 56 states, window 0xCC00CC0000000000 = [2,4)^3 contains 42",
            (56, True, True, 56), (len(body), window == cube, 42 in window, len(frozenset(range(64)) - Delta8)))
    Ex0 = frozenset(w for w in range(64) if w != 42 and ((w ^ 42) & 3) == 0)
    A.check("38.61-C16 punctured X-zero plane: 16 - 1 = 15 states, frequency 15/63 = 5/21",
            (15, F(5, 21)), (len(Ex0), freq(Ex0)))
    for tag, name, chans in (("r1", "bitboard masks of Section 38.50", bitboard_channels()),
                             ("r2", "delta reading, (i,j) = (k+1,k+2)",
                              channels_from_delta(lambda k: ((k + 1) % 3, (k + 2) % 3))),
                             ("r3", "delta reading, (i,j) = (k+2,k+1)",
                              channels_from_delta(lambda k: ((k + 2) % 3, (k + 1) % 3)))):
        disjoint = all(not (chans[a] & chans[b]) for a in range(3) for b in range(a + 1, 3))
        cover = frozenset().union(*chans) == frozenset(range(64)) - {42}
        A.check("38.61-C17%s three Fano channels (%s): sizes, disjoint cover, visits, frequency" % (tag, name),
                ([21, 21, 21], True, [21, 21, 21], F(1, 3)),
                ([len(c) for c in chans], disjoint and cover,
                 [sum(1 for w in orbit if w in c) for c in chans], freq(chans[0])))
    w0_listed = [43, 62, 18, 6, 63, 19, 7]
    chans_a = channels_from_delta(lambda k: ((k + 1) % 3, (k + 2) % 3))
    A.check("38.61-C17b Section 38.50 hand list for channel X lies in the delta-reading channel 0",
            True, all(w in chans_a[0] for w in w0_listed))

    # C18 linear complexity and reconstruction
    dseq = [w ^ 42 for w in orbit] * 3
    wseq = orbit * 3
    lc_d = [C.berlekamp_massey([(d >> k) & 1 for d in dseq[:126]])[0] for k in range(6)]
    lc_w = [C.berlekamp_massey([(w >> k) & 1 for w in wseq[:126]])[0] for k in range(6)]
    A.check("38.61-C18 linear complexity of centred bit streams (all 6) and raw bit streams (at most 7)",
            (6, 7), (max(lc_d), max(lc_w)), "raw per-bit LC = %s" % lc_w)
    ok12 = True
    for k in range(6):
        bits = [(d >> k) & 1 for d in dseq]
        L, conn = C.berlekamp_massey(bits[:12])
        ok12 &= C.lfsr_extend(bits[:12], conn, 189) == bits[:189]
    ok14 = True
    for k in range(6):
        bits = [(w >> k) & 1 for w in wseq]
        L, conn = C.berlekamp_massey(bits[:14])
        ok14 &= C.lfsr_extend(bits[:14], conn, 189) == bits[:189]
    A.check("38.61-C19 12 centred scalar taps (2 x 6) and 14 raw scalar taps (2 x 7) reconstruct every bit stream",
            (True, True), (ok12, ok14))
    A.check("38.61-C20 S42(0) = 61, which is not 0 (the raw stream is affine)", 61, S42(0))
    # vector reconstruction: count next-state options for n observed consecutive states
    lin_opts = {n: continuations_linear(dseq, n) for n in range(2, 9)}
    aff_opts = {n: continuations_affine(wseq, n) for n in range(2, 10)}
    lin_fits = {n: consistent_linear_fits(dseq, n) for n in range(2, 9)}
    tap_fits = {n: galois_tap_fits(dseq, n) for n in range(2, 4)}
    min_lin = min(n for n in lin_opts if lin_opts[n] == 1)
    min_aff = min(n for n in aff_opts if aff_opts[n] == 1)
    row_lin = {n: rowwise_counts(dseq, n, False) for n in range(2, 9)}
    row_aff = {n: rowwise_counts(wseq, n, True) for n in range(2, 10)}
    if any(row_lin[n] != (lin_fits[n], lin_opts[n]) for n in row_lin) or \
            any(row_aff[n][1] != aff_opts[n] for n in row_aff):
        raise SystemExit("internal disagreement between the rank method and row enumeration")
    A.check("38.61-C21 unknown linear map: least number of consecutive centred full states that fixes the orbit; "
            "next-state options after 6 and after 7 states",
            (7, 64, 1), (min_lin, lin_opts[6], lin_opts[7]),
            "row enumeration (fitting maps, next states) after 6 and 7 states: %s, %s; with the map S42 known "
            "1 state is enough; Galois form with unknown taps: %s fitting tap vector(s) after 2 states"
            % (row_lin[6], row_lin[7], tap_fits[2]))
    A.check("38.61-C22 unknown affine map (offset 42 unknown): least number of consecutive raw full states; "
            "next-state options after 7 and after 8 states",
            (8, 64, 1), (min_aff, aff_opts[7], aff_opts[8]),
            "row enumeration (fitting maps, next states) after 7 and 8 states: %s, %s" % (row_aff[7], row_aff[8]))
    all_starts = all(
        (continuations_linear(dseq[s:s + 9], 6), continuations_linear(dseq[s:s + 9], 7),
         continuations_affine(wseq[s:s + 10], 7), continuations_affine(wseq[s:s + 10], 8)) == (64, 1, 64, 1)
        for s in range(63))
    A.check("38.61-C22b the counts of C21 and C22 hold from every one of the 63 starting states of the orbit",
            True, all_starts)

    # C23-C25 rational Cayley rotation
    grid_ok = all((v * v - u * u) ** 2 + 4 * u * u * v * v == (v * v + u * u) ** 2
                  for u in range(5) for v in range(5))
    full_ok = True
    for u, v, a, b in product(range(5), range(5), range(3), range(3)):
        x = (v * v - u * u) * a - 2 * u * v * b
        y = 2 * u * v * a + (v * v - u * u) * b
        full_ok &= x * x + y * y == (u * u + v * v) ** 2 * (a * a + b * b)
    A.check("38.61-C23 identities (v^2-u^2)^2 + 4u^2v^2 = (v^2+u^2)^2 and x^2+y^2 = R^2(a^2+b^2) "
            "(checked on a grid that bounds each variable degree, hence as polynomial identities)",
            (True, True), (grid_ok, full_ok))
    rows = []
    for u, v in ((1, 2), (2, 3), (1, 3), (3, 4)):
        R = u * u + v * v
        x, y = (v * v - u * u) * 1 - 0, 2 * u * v * 1 + 0
        rows.append((R, (x, y), F(x * x + y * y, R * R), F(abs(x) + abs(y), R)))
    A.check("38.61-C24 (u,v) = (1,2),(2,3),(1,3),(3,4): R, image, L2 sum, L1 sum",
            [(5, (3, 4), F(1), F(7, 5)), (13, (5, 12), F(1), F(17, 13)),
             (10, (8, 6), F(1), F(7, 5)), (25, (7, 24), F(1), F(31, 25))], rows)
    A.check("38.61-C24b (u,v)=(1,2): (3/5, 4/5), 9/25 + 16/25 = 1, |3|+|4| = 7 != 5",
            ((F(3, 5), F(4, 5)), F(1), 7, 5), ((F(3, 5), F(4, 5)), F(9, 25) + F(16, 25), 3 + 4, 5))
    p_hits = [p for p in range(1, 11) if F(3, 5) ** p + F(4, 5) ** p == 1]
    A.check("38.61-C25 among exponents p = 1..10 only p = 2 conserves |x|^p + |y|^p for (3/5, 4/5)",
            [2], p_hits, "the general 'only quadratic' claim is not a finite statement")

    # C26 Born weight over the 512 hidden labels, exhaustive in (alpha1, alpha2, e1, e2)
    outcomes = {True: set(), False: set()}
    for a1, a2 in product((1, -1), repeat=2):
        for e1 in range(512):
            for e2 in range(512):
                acc = {}
                acc[e1] = acc.get(e1, 0) + a1
                acc[e2] = acc.get(e2, 0) + a2
                outcomes[e1 == e2].add(sum(s * s for s in acc.values()))
    literal = set()
    for a1, a2 in product((1, -1), repeat=2):
        for e1 in (0, 255, 511):
            for e2 in range(512):
                total = 0
                for e in range(512):
                    s = (a1 if e1 == e else 0) + (a2 if e2 == e else 0)
                    total += s * s
                literal.add((e1 == e2, a1 == a2, total))
    A.check("38.61-C26 W_Born: e1 = e2 gives {0, 4}; e1 != e2 gives {2}",
            (frozenset({0, 4}), frozenset({2})), (frozenset(outcomes[True]), frozenset(outcomes[False])))
    A.check("38.61-C26b literal 512-term sums: same label anti-phase 0, in-phase 4; distinct labels 2",
            frozenset({(True, False, 0), (True, True, 4), (False, False, 2), (False, True, 2)}),
            frozenset(literal))

    # C27 foveated slot count quoted from Section 38.50
    A.check("38.61-C27 63K + 1 = 3(21K) + 1 for K = 1..4 gives 64, 127, 190, 253",
            [64, 127, 190, 253], [3 * (21 * K) + 1 for K in range(1, 5)])
    return A.report()


if __name__ == "__main__":
    C.selftest_f4()
    C.run(main)
