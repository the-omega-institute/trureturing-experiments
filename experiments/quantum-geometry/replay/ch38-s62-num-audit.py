"""Independent exact recomputation of the finite claims of Section 38.62.

Integers and fractions only; exhaustive enumeration wherever the claim is finite.
Decimals printed on the page are compared with exact values rounded half up;
irrational values are bracketed by exact rational intervals.
Run: python3 ch38-s62-num-audit.py [--control]
Exit code 2 when a recomputed value differs from the page value.
"""
import os
import sys
from fractions import Fraction
from itertools import combinations, product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ch38_s60_s64_num_audit_common as C  # noqa: E402

F = Fraction
I0 = range(64)


def c_axis(ai, bi):
    if ai != 0:
        return 1
    return 4 if bi == 2 else 0


def preimages_42(H):
    return sum(1 for x in I0 if C.act(H, x) == 42)


def P(i, q):
    return C.make(4 ** i, 42 ^ (q * 4 ** i))


def survivors(ops, domain=I0):
    return frozenset(x for x in domain if all(C.act(H, x) != 42 for H in ops))


def is_affine_subspace(S):
    """S is a coset b + V of an F4-subspace V of F4^3 (axis codes, XOR as addition)."""
    S = frozenset(S)
    b = min(S)
    V = frozenset(s ^ b for s in S)
    closed_add = all((u ^ v) in V for u in V for v in V)
    closed_mul = all(C.MUL6[C.from_axes((lam, lam, lam))][v] in V for lam in range(4) for v in V)
    return closed_add and closed_mul


def R(b, p):
    return (1 - (1 - p) ** 3) ** b


def R_poly(b):
    """Integer coefficients of R_b(p) (index = power of p)."""
    one_minus_p_cubed = C.p_pow([F(1), F(-1)], 3)
    inner = C.p_add([F(1)], C.p_neg(one_minus_p_cubed))
    return C.p_pow(inner, b)


def fixed_point_poly(b):
    """g(p) = (R_b(p) - p) / (p (1 - p)) with integer coefficients."""
    f = C.p_add(R_poly(b), [F(0), F(-1)])
    assert f[0] == 0
    f = f[1:]  # divide by p
    q, r = C.p_divmod(f, [F(1), F(-1)])  # divide by (1 - p)
    assert C.p_is_zero(r)
    assert all(c.denominator == 1 for c in q)
    return [int(c) for c in q]


def bisect_root(b, lo, hi, width):
    """Exact rational bracket of the unique root of R_b(p) - p in (lo, hi)."""
    flo = R(b, lo) - lo
    fhi = R(b, hi) - hi
    assert flo < 0 < fhi
    while hi - lo > width:
        mid = (lo + hi) / 2
        fm = R(b, mid) - mid
        if fm == 0:
            return mid, mid
        if fm < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def trunc_digits(q, n):
    q = Fraction(q)
    k = (q.numerator * 10 ** n) // q.denominator
    s = str(k).rjust(n + 1, "0")
    return s[:-n] + "." + s[-n:]


def main(control):
    A = C.Audit("Section 38.62 finite claims", control)

    # C01 scale of the nested tower
    A.check("38.62-C01 64^4 = 2^24 = 16777216 and 63*4 + 1 = 253", (16777216, 16777216, 253),
            (64 ** 4, 2 ** 24, 63 * 4 + 1))
    A.check("38.62-C01b 4 operators composed in a K = 4 chain need K - 1 = 3 multiplications",
            (4, 3), (4, 4 - 1), "the page's '4 forward composition steps' counts operators")
    A.check("38.62-C01c exact survivor counts on 64^K states fit in 6K + 1 bits (K = 1..10)",
            True, all((64 ** K).bit_length() == 6 * K + 1 for K in range(1, 11)))
    A.check("38.62-C01d separator table 4^w = 2^(2w) and sqrt(64^K) = 2^(3K) (w, K = 1..10)",
            True, all(4 ** w == 2 ** (2 * w) for w in range(1, 11))
            and all((2 ** (3 * K)) ** 2 == 64 ** K for K in range(1, 11)))

    # C02 isomorphism M4096 = (F4 x| F4)^3 axis by axis
    mul_axiswise = all(C.axes(C.MUL6[a][x]) == tuple(C.F4_MUL[ai][xi] for ai, xi in zip(C.axes(a), C.axes(x)))
                       for a in I0 for x in I0)
    xor_axiswise = all(C.axes(u ^ v) == tuple(ui ^ vi for ui, vi in zip(C.axes(u), C.axes(v)))
                       for u in I0 for v in I0)
    bij = len({(C.axes(H >> 6), C.axes(H & 63)) for H in range(4096)}) == 4096
    A.check("38.62-C02 M4096 is the product of three copies of the 16-element affine monoid of F4",
            (True, True, True, 16 ** 3), (mul_axiswise, xor_axiswise, bij, 4096))

    # C03 the 8-operator chain
    chain = [2730, 1386, 2730, 1066, 2730, 1365, 4053, 2730]
    total, partial = C.fold(chain)
    seq_ok = True
    for x in I0:
        y = x
        for H in chain:
            y = C.act(H, y)
        seq_ok &= y == C.act(total, x)
    A.check("38.62-C03 fold of [2730,1386,2730,1066,2730,1365,4053,2730] = 1072 = 0x430 = (16,48)",
            (1072, "0x430", (16, 48), True), (total, hex(total), C.split(total), seq_ok))
    A.check("38.62-C04 partial products and number of multiplications",
            ([2730, 2688, 4074, 3082, 1061, 1072, 3125, 1072], 7), (partial, len(chain) - 1))
    A.check("38.62-C05 2730 * 4053 = 1344 (identity)", 1344, C.star(2730, 4053))
    a, b = C.split(total)
    cs = tuple(c_axis(ai, bi) for ai, bi in zip(C.axes(a), C.axes(b)))
    A.check("38.62-C06 a = 16 = (0,0,1), b = 48 = (0,0,3), c-factors (0, 0, 1), product 0, P = 0",
            ((0, 0, 1), (0, 0, 3), (0, 0, 1), 0, F(0)),
            (C.axes(a), C.axes(b), cs, cs[0] * cs[1] * cs[2], F(preimages_42(total), 64)))

    # C07 42-preimage spectrum over all 4096 operators
    spectrum = {}
    formula_ok = 0
    rank_of_value = {}
    for H in range(4096):
        a, b = C.split(H)
        c = 1
        for ai, bi in zip(C.axes(a), C.axes(b)):
            c *= c_axis(ai, bi)
        n = preimages_42(H)
        formula_ok += 1 if c == n else 0
        spectrum[n] = spectrum.get(n, 0) + 1
        if n:
            rank_of_value.setdefault(n, set()).add(C.rank(H))
    A.check("38.62-C07 product formula equals exhaustive 42-preimage count for 4096/4096 operators",
            4096, formula_ok)
    A.check("38.62-C08 spectrum values and counts [1899, 1728, 432, 36, 1] for [0, 1, 4, 16, 64]",
            {0: 1899, 1: 1728, 4: 432, 16: 36, 64: 1}, spectrum)
    A.check("38.62-C08b counts as (12+1+3)^3 expansion: 12^3, 3*12^2, 3*12, 1, remainder",
            (1728, 432, 36, 1, 1899, 4096),
            (12 ** 3, 3 * 12 ** 2, 3 * 12, 1, 16 ** 3 - 12 ** 3 - 3 * 12 ** 2 - 3 * 12 - 1, (12 + 1 + 3) ** 3))
    pairs = [c_axis(ai, bi) for ai in range(4) for bi in range(4)]
    A.check("38.62-C09 single-axis pairs: 12 give c = 1, 1 gives c = 4, 3 give c = 0",
            (12, 1, 3), (pairs.count(1), pairs.count(4), pairs.count(0)))
    A.check("38.62-C10 probabilities P(H*x = 42) take the values {0, 1/64, 1/16, 1/4, 1}",
            frozenset({F(0), F(1, 64), F(1, 16), F(1, 4), F(1)}),
            frozenset(F(n, 64) for n in spectrum))
    A.check("38.62-C10b preimage counts 1, 4, 16, 64 occur exactly at ranks 3, 2, 1, 0; the 64 case is H = 42",
            ({1: {3}, 4: {2}, 16: {1}, 64: {0}}, [42]),
            ({k: v for k, v in sorted(rank_of_value.items())}, [H for H in range(4096) if preimages_42(H) == 64]))

    # C11 forward image sizes
    sizes = {}
    affine_ok = True
    for H in range(4096):
        im = C.image(H)
        sizes[len(im)] = sizes.get(len(im), 0) + 1
        affine_ok &= len(im) == 4 ** C.rank(H) and is_affine_subspace(im)
    A.check("38.62-C11 every image is a nonempty affine subspace of size 4^r in {1,4,16,64}",
            (True, frozenset({1, 4, 16, 64})), (affine_ok, frozenset(sizes)))
    A.check("38.62-C11b number of operators with image size 0, 48, 56 or 63", 0,
            sum(sizes.get(s, 0) for s in (0, 48, 56, 63)))
    A.check("38.62-C11c T_1344 avoids 42 on 63 states; a Chair7 clause keeps 56; a plane puncture keeps 48",
            (63, 56, 48), (len(survivors([1344])), len(C.avoid((0, 1, 2), [(1, 1, 1)])), len(survivors([P(0, 0)]))))

    # C12 axis-plane puncture operators
    def_ok = all((C.act(P(i, q), x) == 42) == (C.axes(x)[i] == q)
                 for i in range(3) for q in range(4) for x in I0)
    A.check("38.62-C12 P_(i,q) * x = 42 iff x_i = q (all i, q, x); each keeps 48/64 = 3/4",
            (True, F(3, 4)), (def_ok, F(len(survivors([P(0, 0)])), 64)))
    C9 = [P(i, q) for i in range(3) for q in (0, 1, 3)]
    A.check("38.62-C13 C9 codes", [106, 107, 105, 298, 302, 294, 1066, 1082, 1050], C9)
    A.check("38.62-C14 S(C9) = {42}; with 104 = P_(0,2) the intersection is empty; 104 * 42 = 42 (both readings)",
            (frozenset({42}), 104, frozenset(), 42, 42),
            (survivors(C9), P(0, 2), survivors(C9 + [104]), C.star(104, 42), C.act(104, 42)))
    on42 = [C.act(H, 42) for H in C9]
    on21 = [C.act(H, 21) for H in C9]
    A.check("38.62-C15 table outputs on 42", [40, 41, 43, 34, 38, 46, 10, 26, 58], on42)
    A.check("38.62-C16 table outputs on 21", [43, 42, 40, 46, 42, 34, 58, 42, 10], on21)
    run_counts = [64] + [len(survivors(C9[:k])) for k in range(1, 10)] + [len(survivors(C9 + [104]))]
    A.check("38.62-C17 cumulative survivors 64,48,32,16,12,8,4,3,2,1,0",
            [64, 48, 32, 16, 12, 8, 4, 3, 2, 1, 0], run_counts)
    A.check("38.62-C17b prefix counts after 3, 6, 9 operators are 16, 4, 1; the others are not powers of 4",
            ([16, 4, 1], [48, 32, 12, 8, 3, 2], True),
            ([run_counts[3], run_counts[6], run_counts[9]],
             [run_counts[k] for k in (1, 2, 4, 5, 7, 8)],
             all(run_counts[k] not in (1, 4, 16, 64) for k in (1, 2, 4, 5, 7, 8))))
    A.check("38.62-C18 104 = (1,40) is idempotent; 104 * 21 = 41", ((1, 40), True, 41),
            (C.split(104), C.is_idempotent(104), C.act(104, 21)))
    comp, _ = C.fold(C9)
    A.check("38.62-C19 composite 1050 * ... * 106 = 42 with image {42}", (42, frozenset({42})),
            (comp, C.image(comp)))
    A.check("38.62-C20 42 passes 9/9; 21 hits 42 at 107, 302, 1082 (3 times)",
            (9, [107, 302, 1082]), (sum(1 for v in on42 if v != 42), [H for H, v in zip(C9, on21) if v == 42]))
    reach = set()
    for k in range(0, 13):
        for ops in combinations([P(i, q) for i in range(3) for q in range(4)], k):
            reach.add(len(survivors(ops)))
    A.check("38.62-C21 example sizes 48, 32, 16, 4, 1, 0 are reachable by axis-plane punctures",
            True, {48, 32, 16, 4, 1, 0} <= reach, "all reachable sizes: %s" % sorted(reach))

    # C22 renormalisation map
    p = F(1, 2)
    A.check("38.62-C22 OR step: 1 - (1-p)^3 = 3p - 3p^2 + p^3 (7 signed terms by inclusion-exclusion), at 1/2 gives 7/8",
            (True, 7, F(7, 8)),
            (all(1 - (1 - t) ** 3 == 3 * t - 3 * t * t + t ** 3 for t in (F(k, 7) for k in range(8))),
             2 ** 3 - 1, 1 - (1 - p) ** 3))
    deriv_ok = True
    ends_ok = True
    for b in range(2, 21):
        poly = R_poly(b)
        d = C.p_deriv(poly)
        # formula 3b (1-p)^2 (1-(1-p)^3)^(b-1)
        inner = C.p_add([F(1)], C.p_neg(C.p_pow([F(1), F(-1)], 3)))
        formula = C.p_mul([F(3 * b)], C.p_mul(C.p_pow([F(1), F(-1)], 2), C.p_pow(inner, b - 1)))
        deriv_ok &= C.p_trim(d) == C.p_trim(formula)
        ends_ok &= (C.p_eval(poly, F(0)) == 0 and C.p_eval(poly, F(1)) == 1
                    and C.p_eval(d, F(0)) == 0 and C.p_eval(d, F(1)) == 0)
    A.check("38.62-C23 R_b' formula and R_b(0)=0, R_b(1)=1, R_b'(0)=R_b'(1)=0 for b = 2..20",
            (True, True), (deriv_ok, ends_ok))
    uniq = {}
    for b in range(2, 41):
        g = fixed_point_poly(b)
        uniq[b] = C.descartes_unit_interval(g)
    A.check("38.62-C24 exactly one simple interior fixed point p_c(b) for every b = 2..40 (Descartes count 1)",
            True, all(v == 1 for v in uniq.values()),
            "no proof is printed for all b >= 2; checked here for b = 2..40 only")
    signs_ok = all(R(b, F(1, 1000)) - F(1, 1000) < 0 and R(b, F(999, 1000)) - F(999, 1000) > 0
                   for b in range(2, 41))
    A.check("38.62-C24b R_b(p) - p is negative near 0 and positive near 1, so R_b'(p_c) > 1 (b = 2..40)",
            True, signs_ok)
    # b_crit
    l2lo, l2hi = C.ln_bounds(2)
    l87lo, l87hi = C.ln_bounds(F(8, 7))
    blo, bhi = l2lo / l87hi, l2hi / l87lo
    A.check("38.62-C25 b_crit = ln(1/2)/ln(7/8) ~ 5.1909 (rounding certified by rational log bounds)",
            ("5.1909", True), (C.round_half_up(blo, 4), C.rounding_is_certified(blo, bhi, 4)),
            "bracket %s .. %s" % (trunc_digits(blo, 8), trunc_digits(bhi, 8)))
    A.check("38.62-C25b (7/8)^b > 1/2 exactly for b <= 5 and < 1/2 for b >= 6 (b = 1..12)",
            ([1, 2, 3, 4, 5], [6, 7, 8, 9, 10, 11, 12]),
            ([b for b in range(1, 13) if F(7, 8) ** b > F(1, 2)], [b for b in range(1, 13) if F(7, 8) ** b < F(1, 2)]))
    # first steps
    firsts = [R(b, F(1, 2)) for b in range(3, 8)]
    A.check("38.62-C26 p_1 = (7/8)^b for b = 3..7",
            [F(343, 512), F(2401, 4096), F(16807, 32768), F(117649, 262144), F(823543, 2097152)], firsts)
    A.check("38.62-C27 1 - 343/512 = 169/512 = 13^2/8^3", (F(169, 512), F(13 ** 2, 8 ** 3)),
            (1 - F(343, 512), F(169, 512)))
    # trajectories, page decimals
    page_traj = {3: ["0.50000", "0.66992", "0.89595", "0.99662"],
                 4: ["0.50000", "0.58618", "0.74527", "0.93551"],
                 5: ["0.50000", "0.51291", "0.54116", "0.60173"],
                 6: ["0.50000", "0.44880", "0.33296", "0.12092"],
                 7: ["0.50000", "0.39270", "0.16947", "0.00259"]}
    exact = {}
    for b in range(3, 8):
        ps = [F(1, 2)]
        for _ in range(3):
            ps.append(R(b, ps[-1]))
        exact[b] = ps
        A.check("38.62-C28-b%d trajectory b=%d rounded half up to 5 places" % (b, b), page_traj[b],
                [C.round_half_up(q, 5) for q in ps],
                "exact digits: %s" % ", ".join(trunc_digits(q, 9) for q in ps[1:]))
    A.check("38.62-C28b b=3 complement 1 - p_1 ~ 0.33008", "0.33008", C.round_half_up(1 - exact[3][1], 5))
    dens_ok = True
    for b in range(2, 8):
        q = F(1, 2)
        for k in range(0, 4):
            dens_ok &= q.denominator == 2 ** ((3 * b) ** k) and q.numerator % 2 == 1
            if k < 3:
                q = R(b, q)
    A.check("38.62-C29 denominator of p_k is exactly 2^((3b)^k) (b = 2..7, k = 0..3)", True, dens_ok)
    # critical points
    page_pc = {3: "0.3177", 4: "0.4203", 5: "0.4893", 6: "0.5393", 7: "0.5774"}
    for b in range(3, 8):
        lo, hi = bisect_root(b, F(1, 100), F(99, 100), F(1, 10 ** 9))
        A.check("38.62-C30-b%d p_c(%d) ~ %s (exact bracket of width < 1e-9, rounding certified)" % (b, b, page_pc[b]),
                (page_pc[b], True), (C.round_half_up(lo, 4), C.rounding_is_certified(lo, hi, 4)),
                "bracket %s .. %s" % (trunc_digits(lo, 8), trunc_digits(hi, 8)))
    A.check("38.62-C31 R_5(12/25) < 12/25 and R_5(1/2) > 1/2; R_6(1/2) < 1/2 and R_6(11/20) > 11/20",
            (True, True, True, True),
            (R(5, F(12, 25)) < F(12, 25), R(5, F(1, 2)) > F(1, 2), R(6, F(1, 2)) < F(1, 2), R(6, F(11, 20)) > F(11, 20)))
    A.check("38.62-C31b p_c(b) < 1/2 for b = 3, 4, 5 and > 1/2 for b = 6, 7 (sign of R_b(1/2) - 1/2)",
            ([3, 4, 5], [6, 7]),
            ([b for b in range(3, 8) if R(b, F(1, 2)) > F(1, 2)], [b for b in range(3, 8) if R(b, F(1, 2)) < F(1, 2)]))
    A.check("38.62-C31c R_b maps (0,1] into (0,1], so p_K > 0 at every finite depth (b = 2..7, K <= 3)",
            True, all(exact[b][k] > 0 for b in exact for k in range(4)))

    # C32 two-layer experiments
    pairs_1 = sum(1 for x in I0 for y in I0 if C.act(106, x) != 42 and C.act(298, y) != 42)
    pairs_2 = sum(1 for x in I0 for y in I0 if x in survivors([106, 107]) and y in survivors([106, 107]))
    A.check("38.62-C32 uncoupled pairs: 48*48 = 2304 (9/16), 32*32 = 1024 (1/4)",
            (2304, F(9, 16), 1024, F(1, 4)), (pairs_1, F(pairs_1, 4096), pairs_2, F(pairs_2, 4096)))
    xmap = [C.axes(C.act(2730, C.from_axes((t, 0, 0))))[0] for t in range(4)]
    s_in = survivors([106, 107])
    A.check("38.62-C33 2730 on the x axis maps (0,1,2,3) to (2,0,1,3); S_in = {x_x in {2,3}} has 32 states",
            ([2, 0, 1, 3], True, 32, frozenset({1, 3})),
            (xmap, s_in == frozenset(x for x in I0 if C.axes(x)[0] in (2, 3)), len(s_in),
             frozenset(C.axes(C.act(2730, x))[0] for x in s_in)))
    pulls = [C.star(Q, 2730) for Q in (107, 105, 106, 104)]
    pull_ok = all(C.act(C.star(Q, 2730), x) == C.act(Q, C.act(2730, x)) for Q in (107, 105, 106, 104) for x in I0)
    A.check("38.62-C34 pullbacks 107*2730 = 169, 105*2730 = 171, 106*2730 = 168, 104*2730 = 170",
            ([169, 171, 168, 170], True), (pulls, pull_ok))
    anti = len(survivors([106, 107, 169, 171]))
    same = len(survivors([106, 107, 168, 170]))
    anti_direct = sum(1 for x in I0 if x in s_in and all(C.act(Q, C.act(2730, x)) != 42 for Q in (107, 105)))
    same_direct = sum(1 for x in I0 if x in s_in and all(C.act(Q, C.act(2730, x)) != 42 for Q in (106, 104)))
    A.check("38.62-C35 joint survivors: anti-phase 0 (0/64), in-phase 32 (32/64 = 1/2), direct loop count agrees",
            (0, 32, F(1, 2), 0, 32), (anti, same, F(same, 64), anti_direct, same_direct))
    marg = [F(len(survivors(Q)), 64) for Q in ([107, 105], [106, 104], [106, 107])]
    naive = marg[0] * marg[2]
    A.check("38.62-C36 marginals 1/2, 1/2, 1/2; naive product 1/4 = 16/64; in-phase result is twice the naive",
            ([F(1, 2), F(1, 2), F(1, 2)], F(16, 64), True), (marg, naive, F(same, 64) == 2 * naive))
    return A.report()


if __name__ == "__main__":
    C.selftest_f4()
    C.run(main)
