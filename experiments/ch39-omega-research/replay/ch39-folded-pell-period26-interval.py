"""Exact outward-interval certificate for the period-26 class (r,b)=(2,3)."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CMIN, CMAX = Q(16257, 20000), Q(203233, 250000)
M, DELTA, THETA = Q(137, 10000), Q(47620758, 10**12), Q(51667097, 10**12)
CENSUS_GRID, GRID = 10**12, 10**16
S, S2, S3, S4 = GRID, GRID**2, GRID**3, GRID**4
MAX_DEPTH, MAX_PASSES = 5, 2


def ceildiv(numerator, denominator):
    return -((-numerator) // denominator)


def enclose(x, grid=GRID):
    n = x.numerator * grid
    return n // x.denominator, ceildiv(n, x.denominator)


def e_of(c):
    return (1 - c) / (1 + c)


def g(e, x):
    return (e + x) / (1 + e*x)


def prefactor(c):
    return c**9 / (1 - e_of(c))**17


EMIN, EMAX = e_of(CMAX), e_of(CMIN)
H = g(EMAX, M)**2
LAMBDA = EMIN * g(EMIN, -M)
T = EMIN**2 / 2
FMIN, FMAX = prefactor(CMAX), prefactor(CMIN)


def checked_dfa():
    native = run_path(str(HERE / 'ch39-folded-pell-native-language.py'))
    dfa = native['TRANSITIONS']
    assert native['ACCEPTING'] == {0, 2, 4, 10}
    outer = {0, 2, 3, 7, 8, 13}
    for state, targets in enumerate(dfa):
        for row, target in enumerate(targets):
            if target in outer:
                assert state in outer and dfa[target][row] not in outer
    left, right = {4, 14}, {9, 10}
    assert all(set(dfa[q]) <= right for q in left)
    assert all(set(dfa[q]) <= left for q in right)
    assert {follow(dfa, q, '132') for q in left} == {10}
    assert {follow(dfa, q, '231') for q in right} == {4}
    assert {follow(dfa, q, '132') for q in right} == {14}
    assert {follow(dfa, q, '231') for q in left} == {9}
    assert M < EMIN < EMAX < 1 and H < M and 2*M*M < M
    assert 0 < LAMBDA < H and 0 < T < M and CMAX < Q(8, 9)
    return dfa


def follow(dfa, state, word):
    for row in word:
        state = dfa[state][int(row) - 1]
    return state


def signed_numerator(e_low, e_high, h, upper):
    return 1 + (e_high if (h >= 0) == upper else e_low) * h


def entry_box(kind):
    if kind == 'switch':
        return T, M, -H, -LAMBDA
    trace_low, trace_high, h_low, h_high = T, M, LAMBDA, M
    for _ in range(1 if kind == 'terminal' else 8):
        h_low, h_high = trace_low*h_low, trace_high*h_high
        trace_low, trace_high = trace_low**2/2, 2*trace_high**2
    if kind == 'terminal':
        return max(trace_low, THETA), trace_high, -h_high, min(-h_low, -DELTA)
    return trace_low, trace_high, h_low, h_high


@lru_cache(None)
def streak_bounds(kind, length):
    """Reconstruct the recovered tests on the three entry types of this class."""
    t0, t1, h0, h1 = entry_box(kind)
    classic = signed_numerator(EMIN, EMAX, h1, True)
    if length >= 2:
        classic *= (1 + EMAX*g(EMAX, t1)*g(EMAX, h1)) * (1 + EMAX*H)**(length-2)
    classic_grid = CENSUS_GRID**length
    classic = Q(enclose(classic, classic_grid)[1], classic_grid)

    def down(x):
        return Q(enclose(x, CENSUS_GRID)[0], CENSUS_GRID)

    def up(x):
        return Q(enclose(x, CENSUS_GRID)[1], CENSUS_GRID)

    t0, t1, h0, h1 = down(t0), up(t1), down(h0), up(h1)
    lower, upper = Q(1), Q(1)
    for _ in range(length):
        lower *= down(signed_numerator(EMIN, EMAX, h0, False))
        upper *= up(signed_numerator(EMIN, EMAX, h1, True))
        j0, j1, k0, k1 = g(EMIN, t0), g(EMAX, t1), g(EMIN, h0), g(EMAX, h1)
        assert min(j0, k0) > 0
        t0, t1 = down(j0**2/2), min(M, up(max(j1, k1)**2))
        h0, h1 = down(j0*k0), min(H, up(j1*k1))
    return classic, lower, upper


M_UP, H_UP = enclose(M)[1], enclose(H)[1]
T_BEFORE = enclose(THETA)[0]
H_BEFORE = enclose(-DELTA)[1]
START = (
    (enclose(Q(3, 4))[0], enclose(Q(4, 3))[1]),
    (enclose(Q(49, 50)*(1 + T)**2)[0], S),
    (enclose(T)[0], M_UP),
    (enclose(LAMBDA)[0], H_UP),
)
RETENTION = (enclose(CMIN)[0], enclose(CMAX)[1])


@lru_cache(None)
def parameter_box(c0, c1):
    c_low, c_high = Q(c0, S), Q(c1, S)
    e0, e1 = enclose(e_of(c_high))[0], enclose(e_of(c_low))[1]
    return e0, e1, enclose(prefactor(c_high))[0], enclose(prefactor(c_low))[1]


def advance(row, box, c0, c1, e0, e1):
    (r0, r1), (w0, w1), (t0, t1), (h0, h1) = box
    p0 = r0*r0*S // (S2 + r0*r0)
    p1 = ceildiv(r1*r1*S, S2 + r1*r1)
    if row == '3':
        a0 = a1 = S
        b0, b1 = c0, c1
        j0, j1 = t0, t1
        k0 = 0 if h0 <= 0 <= h1 else min(abs(h0), abs(h1))
        k1 = max(abs(h0), abs(h1))
        r0, r1 = r0*c0 // S, ceildiv(r1*c1, S)
        n0 = n1 = S
        z_p0, z_p1 = p1, p0
    else:
        if row == '1':
            h0, h1 = -h1, -h0
        n0 = S + (e0 if h0 >= 0 else e1)*h0 // S
        n1 = S + ceildiv((e1 if h1 >= 0 else e0)*h1, S)
        a0 = (S-e1)*S2 // (S2 + e1*t1)
        a1 = ceildiv((S-e0)*S2, S2 + e0*t0)
        b0 = n0*S2 // (S2 + e1*t1)
        b1 = ceildiv(n1*S2, S2 + e0*t0)
        j0 = (e0+t0)*S2 // (S2 + e0*t0)
        j1 = ceildiv((e1+t1)*S2, S2 + e1*t1)
        k0 = (e0+h0)*S2 // (S2 + e0*h0)
        k1 = ceildiv((e1+h1)*S2, S2 + e1*h1)
        assert min(a0, b0, j0, k0) > 0
        r0, r1 = r0*n0 // (S-e0), ceildiv(r1*n1, S-e1)
        z_p0, z_p1 = p0, p1

    aa0, aa1, bb0, bb1 = a0*a0, a1*a1, b0*b0, b1*b1
    z0 = w0*(aa0*(S-z_p0)+bb0*z_p0) // S3
    z1 = min(S, ceildiv(w1*(aa1*(S-z_p1)+bb1*z_p1), S3))
    assert 0 <= z0 <= z1 <= S
    w0 = 4*z0*S2 // (S+z0)**2
    w1 = min(S, ceildiv(4*z1*S2, (S+z1)**2))
    v0 = box[1][0]*bb0*p0
    v1 = box[1][1]*bb1*p1
    # v0,v1 have scale S**4. t' numerator uses V², times (K/V)².
    trace_num0 = j0*j0*S4 + k0*k0*v0
    trace_num1 = j1*j1*S4 + k1*k1*v1
    t0 = trace_num0 // (S4*(S+z1))
    t1 = min(M_UP, ceildiv(trace_num1, S4*(S+z0)))
    if row == '3':
        h_products = (j0*h0, j0*h1, j1*h0, j1*h1)
        h0, h1 = min(h_products) // S, ceildiv(max(h_products), S)
    else:
        h0, h1 = j0*k0 // S, ceildiv(j1*k1, S)
        if row == '1':
            h0, h1 = -h1, -h0
    return ((r0, r1), (w0, w1), (t0, t1),
            (max(-H_UP, h0), min(H_UP, h1))), n0, n1


def return_box(word, initial, c_bounds, margins):
    c0, c1 = c_bounds
    e0, e1, mult0, mult1 = parameter_box(c0, c1)
    box = initial
    for index, row in enumerate(word):
        if index == 25:
            r, w, (t0, t1), (h0, h1) = box
            if t1 < T_BEFORE or h0 > H_BEFORE:
                return None, 'terminal_input'
            box = (r, w, (max(t0, T_BEFORE), t1), (h0, min(h1, H_BEFORE)))
        box, n0, n1 = advance(row, box, c0, c1, e0, e1)
        mult0, mult1 = mult0*n0 // S, ceildiv(mult1*n1, S)

    if mult1 < S:
        margins['multiplier_below_minimum_grid_gap'] = min(
            margins.get('multiplier_below_minimum_grid_gap', S), S-mult1)
        return None, 'multiplier_below'
    if mult0 > S:
        margins['multiplier_above_minimum_grid_gap'] = min(
            margins.get('multiplier_above_minimum_grid_gap', S), mult0-S)
        return None, 'multiplier_above'
    overlap = tuple((max(a, c), min(b, d))
                    for (a, b), (c, d) in zip(initial, box, strict=True))
    if any(lo > hi for lo, hi in overlap):
        return None, 'disjoint_return_box'
    (r0, r1), (_, w1), (t0, _), _ = overlap
    r_best = min(max(S, r0), r1)
    lhs = 25*w1*(S+r_best)**2*S
    rhs = 49*(S+t0)**2*(S2+r_best*r_best)
    if lhs < rhs:
        return None, 'score'
    return overlap, None


def class_words(dfa):
    swap = str.maketrans('12', '21')
    for gap_after in range(4):
        kinds = ('terminal',) + tuple(
            'long' if i == gap_after else 'switch' for i in range(4))
        for cuts in combinations(range(1, 17), 4):
            lengths = tuple(b-a for a, b in zip((0,) + cuts, cuts + (17,)))
            side = '2'
            circular = side * lengths[0]
            for kind, length in zip(kinds[1:], lengths[1:]):
                if kind == 'long':
                    circular += '3'*8
                else:
                    side = '1' if side == '2' else '2'
                circular += side*length
            circular += '3'
            word = circular[1:] + circular[0]
            mirror = word.translate(swap)
            assert len(word) == 26 and word.count('3') == 9
            assert word.endswith('132') and mirror.endswith('231')
            assert follow(dfa, 10, word) == 10 and follow(dfa, 4, mirror) == 4
            assert sum(a != '3' and b != '3' and a != b
                       for a, b in zip(word[-1:] + word[:-1], word)) == 3
            assert sum(a == '3' and b != '3'
                       for a, b in zip(word[-1:] + word[:-1], word)) == 2
            yield word, kinds, lengths


def check_point_enclosures():
    for c in (CMIN, (CMIN+CMAX)/2, CMAX):
        c0, c1 = enclose(c)
        e = e_of(c)
        e0, e1, _, _ = parameter_box(c0, c1)
        for u, v, t, d in ((Q(7,10), Q(7,10), Q(1,100), Q(1,200)),
                           (Q(4,5), Q(3,5), Q(1,10000), Q(-1,20000)),
                           (Q(2,5), Q(4,5), Q(1,100), Q(0))):
            initial = tuple(map(enclose, (v/u, u*u+v*v, t, d/v)))
            for row, sign in (('1', -1), ('2', 1), ('3', 0)):
                if sign:
                    denominator = 1+e*t
                    a = (1-e)*u/denominator
                    b = (v+sign*e*d)/denominator
                    j = (e+t)/denominator
                    k = (d+sign*e*v)/denominator
                else:
                    a, b, j, k = u, c*v, t, c*d
                z = a*a+b*b
                expected = (b/a, 4*z/(1+z)**2, (j*j+k*k)/(1+z), j*k/b)
                actual, n0, n1 = advance(row, initial, c0, c1, e0, e1)
                assert all(Q(lo, S) <= x <= Q(hi, S)
                           for x, (lo, hi) in zip(expected, actual, strict=True))
                assert Q(n0, S) <= 1+sign*e*d/v <= Q(n1, S)


def run():
    dfa = checked_dfa()
    check_point_enclosures()
    counts, reasons, margins = Counter(), Counter(), {}
    signatures, words = set(), {}
    for word, kinds, lengths in class_words(dfa):
        assert word not in words
        signature = tuple(sorted(zip(kinds, lengths)))
        signatures.add(signature)
        tests = [streak_bounds(kind, length) for kind, length in signature]
        classic, lower, upper = (prod(column) for column in zip(*tests, strict=True))
        passed = (FMAX*classic >= 1, FMIN*lower <= 1, FMAX*upper >= 1)
        for key, ok in zip(('r496_pass', 'lower_pass', 'upper_pass'), passed, strict=True):
            counts[key] += ok
        counts['all_pass'] += all(passed)
        words[word] = all(passed)
    counts['ordered_before'] = len(words)
    counts['signatures'] = len(signatures)
    assert counts == {
        'r496_pass': 7280, 'lower_pass': 7280, 'upper_pass': 5972,
        'all_pass': 5972, 'ordered_before': 7280, 'signatures': 441,
    }

    per_word = {word: [] for word, passed in words.items() if passed}
    maps = 0
    pending = [(word, START, RETENTION) for word in per_word]
    depth_summary = []
    remaining_leaves = []
    for depth in range(MAX_DEPTH + 1):
        if not pending:
            break
        next_pending = []
        unresolved = 0
        evaluated = len(pending)
        for word, box, c_bounds in pending:
            reason = None
            for _ in range(MAX_PASSES):
                maps += 1
                narrowed, reason = return_box(word, box, c_bounds, margins)
                if reason:
                    reasons[reason] += 1
                    per_word[word].append(reason)
                    break
                box = narrowed
            if reason:
                continue
            if depth < MAX_DEPTH:
                # Four subdivisions in the initial ratio, one in common retention.
                split_retention = depth == 3
                lo, hi = c_bounds if split_retention else box[0]
                if hi-lo >= 2:
                    mid = (lo+hi)//2
                    for sub in ((lo, mid), (mid, hi)):
                        if split_retention:
                            next_pending.append((word, box, sub))
                        else:
                            next_pending.append((word, (sub,) + box[1:], c_bounds))
                    continue
            per_word[word].append('unresolved')
            remaining_leaves.append((word, depth, box, c_bounds))
            unresolved += 1
        depth_summary.append({'depth': depth, 'boxes': evaluated,
                              'next_boxes': len(next_pending), 'unresolved_here': unresolved})
        pending = next_pending
    assert not pending and all(per_word.values())
    unresolved_words = sorted(word for word, leaves in per_word.items()
                              if 'unresolved' in leaves)
    summary = {
        'class': [2, 3],
        'census_recomputed_for_one_orientation': dict(counts),
        'interval_maps': maps,
        'exact_coordinate_check_count': 27,
        'box_depth': depth_summary,
        'interval_leaf_exclusions': dict(reasons),
        'strict_multiplier_margins': margins,
        'interval_excluded_words_one_orientation': len(per_word)-len(unresolved_words),
        'unresolved_words_one_orientation': len(unresolved_words),
        'first_unresolved_words_one_orientation': unresolved_words[:5],
        'phase_and_leaf_sha256': sha256(json.dumps(
            [words, per_word], sort_keys=True, separators=(',', ':')).encode()).hexdigest(),
    }
    assert summary['phase_and_leaf_sha256'] == (
        '0c661116da1257d2a213984361e2d84db646f621d92178903d1f3e920e34ec25'
    )
    assert maps == 6765 and len(unresolved_words) == 9
    return summary, sorted(remaining_leaves)
