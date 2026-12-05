"""Enumerate the native signed Hurwitz operators and their Robin-table members."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz, fmpz_mat


dictionary = run_path(str(Path(__file__).with_name("robin-ray-dictionaries.py")))


def left_matrix(q):
    w, i, j, k = q
    return fmpz_mat([[w, -i, -j, -k], [i, w, -k, j], [j, k, w, -i], [k, -j, i, w]])


def bilateral_products(quaternions):
    # C L_v C is right multiplication by conjugate(v).
    factors = [left_matrix(q) for q in quaternions]
    conjugation = fmpz_mat([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    return [left * conjugation * right * conjugation for left in factors for right in factors]


def scaled_gates():
    # Both half-unit factors have been multiplied by 2, so each gate is 4 U_d.
    return bilateral_products((1, *signs) for signs in product((1, -1), repeat=3))


def check_zero_label_probe(gates):
    # For constant words of depth >=58 the only gate with a parent minimum
    # is gate zero. Three independent slots receive U_d and a two-state
    # reference is left idle. Coordinates of a column are ordered as 1,i,j,k.
    identity = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    products = bilateral_products(identity.tolist())
    # A term (a,b,x,r) places T_ab x in slot one, vec(T_ab) in slots two
    # and three, and the reference in r. Slot normalization is common.
    terms = [(1, 1, 0, 0), (1, 1, 1, 1), (2, 3, 2, 0), (3, 2, 3, 0)]

    def output(gate):
        state = Counter()
        for a, b, x, r in terms:
            matrix = products[4*a+b]
            first = gate * matrix
            pair = gate * matrix * gate.transpose()
            for i, j, k in product(range(4), repeat=3):
                state[i, j, k, r] += int(first[i, x] * pair[j, k])
        return state

    amplitudes = Counter(x for x in output(identity).values() if x)
    assert amplitudes == {1: 10, -1: 6}
    zero = output(gates[0])
    assert sum(x*x for x in zero.values()) == 65536
    for gate in gates[1:]:
        other = output(gate)
        assert sum(x * other[index] for index, x in zero.items()) == 0
    print("Deep constant words: the zero-gate output is orthogonal to all 63 "
          "alternatives after three parallel queries with a two-state reference")


def ray_minimum(q):
    c = arb.const_euler().exp()
    odd = fmpz(q // (q & -q))
    saturation = 2 * arb(odd.divisor_sigma(1)) / odd
    n = fmpz(q)
    k = 0
    while True:
        scale = c * arb(n).log().log()
        # This increasing lower bound covers this endpoint and all successors.
        if k and scale - saturation > best:
            return best, best_k
        margin = scale - arb(n.divisor_sigma(1)) / n
        if k == 0 or margin < best:
            best, best_k = margin, k
        else:
            assert margin > best, "overlapping Arb intervals"
        n *= 64
        k += 1


def certify_minimum(q, expected_k):
    lowest, k = ray_minimum(q)
    assert lowest > 0 and k == expected_k
    print(f"q={q}, unique minimizing k={expected_k}, margin {lowest.str(18)}")


def trial_ratio_bounds(q, bound, primorial):
    """Bound sigma(q)/q after removing every prime at most bound."""
    residual = q
    known = Fraction(1)
    for prime, _ in fmpz(q).gcd(primorial).factor():
        p = int(prime)
        power = 1
        while residual % p == 0:
            residual //= p
            power *= p
        known *= Fraction(p * power - 1, (p - 1) * power)
    lo = arb(known.numerator) / known.denominator
    count = residual.bit_length() // (bound.bit_length() - 1)
    return lo, lo * (arb(bound) / (bound - 1))**count


def check_same_identity_depths(gates):
    identity = fmpz_mat([[int(i == j) for i in range(4)] for j in range(4)])
    assert all(gates[d]**3 == 64 * identity for d in (1, 63))
    c, h = arb.const_euler().exp(), arb(64).log()
    for t, winners in ((69, (2, 1)), (7236, (2, 3))):
        assert t % 3 == 0
        for digit, expected in zip((1, 63), winners):
            q = 64**t + digit * ((64**t - 1) // 63)
            assert q % 2 == 1
            if t == 7236 and digit == 1:
                ell = t + 1
                assert fmpz(ell).is_prime() and 63 % ell
                # Every prime divisor of Phi_ell(64) has order ell and is
                # 1+j*ell. There are at most 6*ell distinct primes, giving
                # this harmonic bound for log(sigma(q)/q).
                lo = arb(1)
                hi = ((1 + arb(6 * ell).log()) / ell).exp()
                assert hi < arb("1.001616")
            else:
                lo, hi = trial_ratio_bounds(q, 10000, fmpz.primorial_ui(10000))
            assert c * arb(q).log().log() > 2 * hi  # positive on the entire ray
            for k in range(expected + 1):
                gain = c * (1 + h / (arb(q).log() + k*h)).log()
                cost = arb(63) / 64**(k+1)
                if k < expected:
                    assert gain < cost * lo
                else:
                    assert gain > cost * hi
            # Each subsequent gain retains at least a third of its value,
            # while the cost decreases by a factor of 64.
        print(f"identity at t={t}: earliest minima {winners[0]} (gate 1), {winners[1]} (gate 63)")


def check_constant_words(indices):
    stride = 64**2 + 64 + 1
    addresses = [64**3 + d * stride for d in range(64)]
    assert all(indices[q - 64**3] == indices[0] for q in addresses)
    minima = [ray_minimum(q) for q in addresses]
    assert Counter(k for _, k in minima) == {0: 20, 1: 44}
    best, k = minima[16]
    assert best > 0 and k == 0 and addresses[16] == 328720
    assert all(other > best for d, (other, _) in enumerate(minima) if d != 16)
    print(f"64 constant identity words: minimum {best.str(18)} at q=328720, k=0")
    return [k for _, k in minima]


def check_first_identity_gaps():
    depths = range(3, 7039, 3)
    pending = {}
    winners = {}
    c, h = arb.const_euler().exp(), arb(64).log()
    for t in depths:
        for digit, q in ((1, (64**(t+1) - 1)//63), (63, 2**(6*t+1) - 1)):
            pending[t, digit] = q, arb(q).log()
    for bound in (1000, 10000, 100000, 1000000, 10000000):
        primorial = fmpz.primorial_ui(bound)
        for key, (q, log_q) in list(pending.items()):
            lo, hi = trial_ratio_bounds(q, bound, primorial)
            if key[0] in (69, 7038) and not c * log_q.log() > 2 * hi:
                continue  # certify strict positivity for both first examples
            for k in range(5):
                threshold = c * (1 + h/(log_q + k*h)).log() * 64**(k+1)/63
                if hi < threshold:
                    # Every earlier increment was strictly negative. This
                    # positive step and all later steps are strictly positive.
                    winners[key] = k
                    del pending[key]
                    break
                if not lo > threshold:
                    break  # refine this ray's divisor interval at the next cutoff
        if not pending:
            break
    assert not pending, f"unresolved minima on {len(pending)} rays"
    gaps = {t: winners[t, 1] - winners[t, 63] for t in depths}
    positive = min(t for t in depths if gaps[t] > 0)
    negative = min(t for t in depths if gaps[t] < 0)
    assert (positive, negative) == (69, 7038)
    for t in (positive, negative):
        print(f"first gap {gaps[t]:+d} at t={t}: "
              f"{winners[t, 1]} (gate 1), {winners[t, 63]} (gate 63)")


def check_first_score_split():
    # At 64**k times an odd parent, the normalized score rises by another
    # frame exactly when F(log(parent) + k*log(64)) > 2*64**k.
    with ctx.workprec(1000):
        h = arb(64).log()
        def threshold_gap(depth, frame, parent):
            inverse_scale = arb(64) ** (-depth)
            if parent == "smallest":
                offset = inverse_scale.log1p()  # parent = 64**depth + 1
            elif parent == "gate 1":
                offset = (arb(64) / 63).log() + (-inverse_scale / 64).log1p()
            else:
                assert parent == "gate 63"
                offset = arb(2).log() + (-inverse_scale / 2).log1p()
            y = (depth + frame) * h + offset
            return 1 + arb(63) / 64 * y.log() / (h / y).log1p() - 2 * 64**frame

        expected_depth = 352193692838012617159905742305392653559253599036186438379914023221186
        previous_depth = 0
        for frame in range(40):
            # Gate 63 gives the largest odd parent. Find the first positive
            # multiple of three at which its score still rises at this frame.
            lower, upper = 0, 1
            while threshold_gap(3 * upper, frame, "gate 63") < 0:
                lower, upper = upper, 2 * upper
            while upper - lower > 1:
                middle = (lower + upper) // 2
                gap = threshold_gap(3 * middle, frame, "gate 63")
                if gap > 0:
                    upper = middle
                else:
                    assert gap < 0
                    lower = middle
            depth = 3 * upper
            assert depth > previous_depth
            previous_depth = depth
            assert threshold_gap(depth, frame, "gate 63") > 0
            if lower:
                assert threshold_gap(3 * lower, frame, "gate 63") < 0
            if frame < 39:
                assert threshold_gap(depth, frame, "smallest") > 0
            else:
                assert depth == expected_depth
                assert -21 < threshold_gap(depth, frame, "gate 1") < -20
                assert 4 < threshold_gap(depth, frame, "gate 63") < 5
                assert threshold_gap(depth, frame - 1, "gate 1") > 0
                assert threshold_gap(depth, frame + 1, "gate 63") < 0
                print(f"first odd-parent score split at t={depth}: "
                      "peaks after 39 (gate 1) and 40 (gate 63) zeros")


def check_two_query_dual(gates, depths):
    # A purified two-query strategy has output components indexed by a,
    # sum_{b,c,d} U[a,b] U[c,d] z[b,c,d]. Track the real symmetric
    # part of the Gram matrix of z and of the first input density matrix.
    data = Path(__file__).with_name("robin-two-query-dual.txt").read_text()
    weights = {}
    for line in data.splitlines():
        index, value = map(int, line.split())
        assert 0 <= index <= 1016 and index not in weights and value
        weights[index] = value
    assert len(weights) == 234 and weights[1016] == 10
    features = []
    for gate in gates:
        output_rows = []
        for a in range(4):
            row = []
            for b, c, d in product(range(4), repeat=3):
                value = int(gate[a, b] * gate[c, d])
                if value:
                    row.append((16*b + 4*c + d, value))
            output_rows.append(row)
        features.append(output_rows)

    gram, density = Counter(), Counter()
    row_id = 0
    for i in range(64):
        for j in range(i):
            if depths[i] == depths[j]:
                continue
            weight = weights.get(row_id, 0)
            if weight:
                for left, right in zip(features[i], features[j]):
                    for k, first in left:
                        for l, second in right:
                            gram[min(k, l), max(k, l)] += weight * first * second
            row_id += 1
    assert row_id == 880
    # Gates are 4U, so the overlaps above represent 256 times each
    # original equation. Use the same scale for the causality constraints.
    for h, k in combinations_with_replacement(range(16), 2):
        weight = 256 * weights.get(row_id, 0)
        for b in range(4):
            gram[16*b + h, 16*b + k] += weight
        if h // 4 == k // 4:
            density[h % 4, k % 4] -= weight
        row_id += 1
    assert row_id == 1016
    for d in range(4):
        density[d, d] += 256 * weights[row_id]
    assert not any(gram.values()) and not any(density.values())
    pair_weight = sum(abs(v) for k, v in weights.items() if k < 880)
    assert Fraction(weights[row_id], pair_weight) == Fraction(5, 153)
    print("Two adaptive queries: 234 integer weights cancel all 2090 coefficients; "
          "the unscaled right side is 10. Some cross-depth overlap is at least 5/153")


def check_parallel_probes(gates, depths):
    # In a constant word (d,d,d), each slot receives the same gate U_d.
    # Every integer relative matrix below is 16 times U_a^T U_b.
    classes = set()
    across_depths = Counter()
    for a, first in enumerate(gates):
        for b, second in enumerate(gates):
            relative = first.transpose() * second
            entries = tuple(relative.entries())
            key = min(entries, tuple(-x for x in entries))
            classes.add(key)
            if depths[a] != depths[b]:
                across_depths[key] += 1

    identity = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    identity_key = tuple((-16 * identity).entries())
    assert len(classes) == 144 and classes - across_depths.keys() == {identity_key}
    assert sum(across_depths.values()) == 2 * 20 * 44

    # A pair of slots with amplitudes X/2 transforms to U X U^T/2.
    # For a four-dimensional idle reference in the second slot it becomes U X/2.
    # D and H are conjugations by i and by (1+i+j+k)/2, respectively.
    d = fmpz_mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    h = fmpz_mat([[1, 0, 0, 0], [0, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0]])

    def paired_overlap(x, relative):
        matrix = x.transpose() * relative * x * relative.transpose()
        return sum(matrix[i, i] for i in range(4))

    for key in classes:
        relative = fmpz_mat(4, 4, key)
        # Tensor-product overlaps multiply. Normalizations and the common
        # integer gate scales leave exact zero tests unchanged.
        d_overlap = paired_overlap(d, relative)
        three_queries = sum(relative[i, i] for i in range(4)) * d_overlap
        four_queries = paired_overlap(h, relative) * d_overlap
        assert (three_queries != 0) == (key == identity_key)
        assert (four_queries != 0) == (key == identity_key)
    print("20 parent and 44 next-frame minima: 1760 ordered cross-depth pairs "
          "cover all 143 nonidentity projective relative operators")
    print("Orthogonal integer probes on all 64 gates: three queries with a "
          "four-dimensional reference, or four queries with no reference")
    check_known_pairs(across_depths, identity)
    check_integral_accuracy(gates, across_depths, identity)
    check_sequential_controls(gates, depths)


def check_integral_accuracy(gates, across_depths, identity):
    # For gates 1 and 63 the overlap is x^T S x / (2 x^T x).
    relative = gates[1].transpose() * gates[63]
    s = (relative + relative.transpose()) / 16
    assert s == fmpz_mat([[1, 1, 0, -1], [1, -1, 1, 0],
                          [0, 1, 1, 1], [-1, 0, 1, -1]])
    e = fmpz_mat([[1], [0], [0], [0]])
    for shift, coords, height in [(2, (1, 0, 1, -1), 41), (4, (1, 1, 1, -2), 433)]:
        w = fmpz_mat(4, 1, coords)
        assert (w.transpose() * s * w)[0, 0] == 1
        assert (e.transpose() * s * w)[0, 0] == shift
        step = (identity - 2*w*w.transpose()*s) * (identity - 2*e*e.transpose()*s)
        assert step.transpose()*s*step == s
        x = step * e
        assert (x.transpose()*x)[0, 0] == height
        assert (x.transpose()*s*x)[0, 0] == 1

    # Coordinate sign changes and permutations preserve every amplitude budget.
    def key(matrix):
        entries = tuple(matrix.entries())
        return min(entries, tuple(-a for a in entries))

    orbit = set()
    for perm in permutations(range(4)):
        for triple in product((1, -1), repeat=3):
            signs = (1, *triple)
            p = fmpz_mat([[signs[i] * int(j == perm[i]) for j in range(4)]
                          for i in range(4)])
            orbit.add(key(p.transpose() * (16*s) * p))
    hits = Counter()
    for entries, count in across_depths.items():
        a = fmpz_mat(4, 4, entries)
        symmetric = key(a + a.transpose())
        if symmetric in orbit:
            hits[symmetric] += count
    assert len(orbit) == 24 and set(hits) == orbit and sum(hits.values()) == 748
    print("Single integer quaternion: overlap 1/82 at squared norm 41, "
          "1/866 at 433; 748 ordered pairs have the same budget curve")


def check_known_pairs(across_depths, identity):
    terms = list(combinations_with_replacement(range(4), 2))

    def monomials(x):
        return tuple(x[i] * x[j] for i, j in terms)

    small = [monomials(x) for x in product(range(-2, 3), repeat=4) if any(x)]
    primitive_mod8 = {tuple(n % 8 for n in monomials(x))
                      for x in product(range(8), repeat=4) if any(n % 2 for n in x)}
    classes, pairs = Counter(), Counter()
    for key, count in across_depths.items():
        a = fmpz_mat(4, 4, key)
        # Divide the integer polynomial x^T a x by its content before reducing.
        coeffs = [int(a[i, i] if i == j else a[i, j] + a[j, i]) for i, j in terms]
        content = gcd(*coeffs) or 1
        coeffs = [c // content for c in coeffs]

        def overlap(monomials):
            return sum(c * m for c, m in zip(coeffs, monomials))

        if a + a.transpose() in (16 * identity, -16 * identity):
            # Every normalized real input has absolute overlap 1/2.
            label = "hard"
        elif any(overlap(v) == 0 for v in small):
            label = "integer"
        else:
            # A rational zero would scale to a primitive integer zero.
            assert all(overlap(v) % 8 for v in primitive_mod8)
            diagonal = {a[i, i] for i in range(4)}
            assert any(x != 0 and -x in diagonal for x in diagonal)
            # Opposite diagonal signs permit a real zero in their coordinate
            # plane. Two equal-norm integer leaves on these axes cancel exactly.
            label = "two leaves"
        classes[label] += 1
        pairs[label] += count
    assert classes == {"integer": 79, "two leaves": 48, "hard": 16}
    assert pairs == {"integer": 876, "two leaves": 748, "hard": 136}
    print("Known-pair query: 876 integer single-leaf witnesses, 748 more "
          "with two integer leaves; 136 have fixed absolute real overlap 1/2")


def check_sequential_controls(gates, depths):
    # A single fixed input goes through U before the pair is disclosed.
    # The control S is chosen using only that pair. Test U S U x for both
    # possible gates. With only native controls, test U S U^2 x instead.
    initial = fmpz_mat([[1], [1], [1], [1]])
    once = [gate * initial for gate in gates]
    twice = [gate * state for gate, state in zip(gates, once)]
    pairs = {(a, b) for a, b in combinations(range(64), 2) if depths[a] != depths[b]}

    def resolved_pairs(states, control):
        outputs = [gate * control * state for gate, state in zip(gates, states)]
        return frozenset((a, b) for a, b in pairs
                         if (outputs[a].transpose() * outputs[b])[0, 0] == 0)

    def first_success_counts(tables):
        pending = pairs.copy()
        counts = []
        for table in tables:
            counts.append(len(pending & table))
            pending -= table
        assert not pending
        return counts

    eye = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    rows = eye.tolist()
    signed_control = fmpz_mat([rows[0], [-n for n in rows[2]], rows[3], rows[1]])
    second_control = fmpz_mat([[-n for n in rows[0]], rows[2], rows[3], rows[1]])
    reversal = fmpz_mat(rows[::-1])
    external = [resolved_pairs(once, c) for c in (signed_control, second_control, reversal)]
    assert first_success_counts(external) == [710, 138, 32]
    native = [resolved_pairs(twice, gate) for gate in gates]
    assert first_success_counts(native[d] for d in (8, 53, 60)) == [666, 176, 38]
    distinct = set(native)
    assert len(distinct) == 48 and max(map(len, distinct)) == 666
    assert all(len(a | b) < len(pairs) for a, b in combinations(distinct, 2))
    print("After the first query, three signed permutations cover all 880 "
          "unordered pairs on a second query. After two uncontrolled queries, "
          "native controls 8, 53, 60 suffice on a third query")


def check_hoggar_labels():
    # Store the unnormalized Gaussian integers, each row having squared norm 12.
    real, imag = [], []
    for shift, phase in product(range(8), repeat=2):
        signs = [(-1)**((phase & (x ^ shift)).bit_count()) for x in range(8)]
        real.append([sign * (-1 if x == shift else 1) for x, sign in enumerate(signs)])
        imag.append([2 * sign if x == shift else 0 for x, sign in enumerate(signs)])
    x, y = fmpz_mat(real), fmpz_mat(imag)
    xx, yy, xy = x * x.transpose(), y * y.transpose(), x * y.transpose()
    gram_re, gram_im = xx + yy, xy - xy.transpose()
    twin_re, twin_im = xx - yy, xy + xy.transpose()
    supports = []
    for i in range(64):
        support = set()
        for j in range(64):
            assert gram_re[i, j]**2 + gram_im[i, j]**2 == (144 if i == j else 16)
            twin_square = twin_re[i, j]**2 + twin_im[i, j]**2
            assert twin_square in (0, 32)
            if twin_square:
                support.add(j)
        assert len(support) == 36
        supports.append(support)
    # The frame operators on C^8 and its symmetric square reach equality
    # in tr(S^2) >= tr(S)^2/dim, giving both moments of each rank-one effect.
    for exponent, dimension in ((1, 8), (2, 36)):
        assert 64 + 64 * 63 * Fraction(1, 9)**exponent == Fraction(64**2, dimension)
    exclusive = {len(a - b) for a, b in combinations(supports, 2)}
    assert exclusive == {16}
    early = Fraction(16, 36)
    assert early == Fraction(64 - 36, 63)  # support bound from the two moments
    assert (1 + early) / 2 == Fraction(13, 18)
    print(f"2016 pairs: overlap 1/3; delayed unambiguous 2/3, fixed unambiguous {early}; "
          "delayed forced 1/2 + sqrt(2)/3, fixed conjugate measurement forced 13/18")
    check_fixed_guess(x, y)


def check_fixed_guess(real_labels, imag_labels):
    real_seed = (-2, -10, 1, 12, -9, -4, 9, -3)
    imag_seed = (-3, 7, 1, 12, -12, 3, -8, 1)
    norm = sum(r*r + i*i for r, i in zip(real_seed, imag_seed))
    totals = [0] * 64
    bases = 0
    for a, b, c in product(range(1, 8), repeat=3):
        if a == b or c in (a, b, a ^ b):
            continue
        bases += 1
        perm = [0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c]
        u = fmpz_mat(8, 1, [real_seed[j] for j in perm])
        v = fmpz_mat(8, 1, [imag_seed[j] for j in perm])
        real = real_labels * u + imag_labels * v
        imag = real_labels * v - imag_labels * u
        weights = [int(r*r + i*i) for r, i in zip(real.entries(), imag.entries())]
        assert sum(weights) == 96 * norm
        for delta in range(1, 64):
            totals[delta] += sum(abs(w - weights[j ^ delta]) for j, w in enumerate(weights))
    assert bases == 168
    probabilities = Counter(Fraction(1, 2) + Fraction(n, 4 * bases * 96 * norm)
                            for n in totals[1:])
    assert probabilities == {Fraction(18065, 23996): 28, Fraction(325175, 431928): 21,
                             Fraction(108443, 143976): 7, Fraction(54227, 71988): 7}
    upper = arb(1)/2 + (128 + 8*arb(2303).sqrt()/3)/1008
    print(f"fixed compulsory guess: guaranteed {min(probabilities)}; "
          f"two-moment upper bound {upper.str(16)}")


def check_constant_word_transition(gates):
    c = arb.const_euler().exp()
    h = arb(64).log()
    # A nonzero repeated digit has the same 2-adic valuation as its last
    # copy. Its divisor-ratio increment is at least 63/(64 * 32).
    deep_upper = c / 58 - arb(63) / (64 * 32)
    assert deep_upper < arb("-0.0000535736")
    # For the all-zero word the arithmetic increment is 63/64**(t+1);
    # the logarithmic increment >= c/(t+1) dominates for every t >= 1.
    assert c > 1 and 64**2 > 63 * 2

    t = 57
    q = 64**t + 32 * ((64**t - 1) // 63)
    odd = q // 32
    assert odd % 2 and odd < 10000**26
    assert all(odd % divisor for divisor in range(3, 10001, 2))
    odd_upper = (arb(10000) / 9999)**26
    gain = c * (1 + h / arb(q).log()).log()
    lo = gain - arb(63) * odd_upper / (64 * 32)
    hi = gain - arb(63) / (64 * 32)
    assert lo > arb("0.00008102988095042") and hi < arb("0.00016111842418174")
    # The next logarithmic gain retains >= 1/3 of this one, whereas its
    # arithmetic cost is divided by 64. Thus a strict first increase persists.
    print("d=32, t=57: 0.00008102988095042 < first increment < 0.00016111842418174; "
          "every nonzero digit at t >= 58 starts with a strictly decreasing step")

    # A singleton remains visible by varying only the right gate already at
    # t=5,6,7. After that fix the left gate to zero, so nonzero digits <=7
    # have their 2-adic factor <=4.
    for depth, left in ((5, 0), (6, 4), (7, 0)):
        base = 64**depth
        digits = range(8 * left, 8 * left + 8)
        winners = [d % 8 for d in digits if ray_minimum(base + d * ((base-1)//63))[1] == 0]
        assert winners == [0]
    assert c/8 < arb(63)/(64*4)
    # For each one-sided cube, the signed sum annihilates every entry of
    # zero, one and two oracle calls, with arbitrary known gates in between.
    signs = [(-1)**i.bit_count() for i in range(8)]
    assert sum(signs) == 0 and signs[0] == 1
    for stride in (1, 8):
        entries = [list(gates[i * stride].entries()) for i in range(8)]
        for col in range(16):
            assert sum(sign * row[col] for sign, row in zip(signs, entries)) == 0
            for other in range(16):
                assert sum(sign * row[col] * row[other] for sign, row in zip(signs, entries)) == 0
    print("two-query alternating sum vanishes on both one-sided sign cubes; "
          "origin membership requires three oracle calls for every t >= 5")


def check_real_labels():
    # First sign +1 identifies a real line; even parity leaves 64 lines.
    rows = [(1, *signs) for signs in product((1, -1), repeat=7) if signs.count(-1) % 2 == 0]
    gram = fmpz_mat(rows) * fmpz_mat(rows).transpose()
    assert len(rows) == 64 and all(gram[i, i] == 8 for i in range(64))
    counts = Counter(abs(int(gram[i, j])) for i, j in combinations(range(64), 2))
    assert counts == {0: 1120, 4: 896}
    print("64 real sign lines: 1120 orthogonal pairs, 896 pairs of overlap 1/2")


def check_depth_four(gates):
    # Vectorizing this matrix gives a two-slot probe. The two identical
    # query gates act by A M A^T; all scale factors are common to the words.
    conjugation = fmpz_mat([[1, 0, 0, 0], [0, -1, 0, 0],
                            [0, 0, -1, 0], [0, 0, 0, -1]])
    probe = conjugation * left_matrix((1, -1, 1, -1)) * conjugation
    groups = {}
    for digit, gate in enumerate(gates):
        output = tuple((gate * probe * gate.transpose()).entries())
        groups.setdefault(output, set()).add(digit)
    fibers = {(0, 4), (1, 3), (2, 5), (6, 7)}
    assert len(groups) == 4
    for labels in groups.values():
        right = tuple(sorted({d % 8 for d in labels}))
        assert right in fibers and len(labels) == 16
    for u, v in combinations(groups, 2):
        assert sum(x*y for x, y in zip(u, v)) == 0
    origin = next(group for group in groups.values() if 0 in group)
    x = 64**4
    assert origin == {d for d in range(64) if ray_minimum(x + d*((x-1)//63))[1] == 0}
    print("depth 4: two queries without a reference identify membership in the right-label pair {0,4}")


def check_origin_tolerance(gates):
    # The relative operator is (4U0)^T (4Ud) = 16A. One query with a
    # maximally entangled reference has overlap tr(A)/4 against the zero gate.
    def trace4(matrix):
        return sum(int(matrix[j, j]) for j in range(4))

    relatives = [gates[0].transpose() * gate for gate in gates]
    one = [Fraction(trace4(a), 64) for a in relatives]
    assert one[0] == 1 and max(abs(v) for v in one[1:]) == Fraction(1, 2)
    assert 2 * gates[0] == gates[1] + gates[2] + gates[4] - gates[7]
    axes = [left_matrix(tuple(int(i == j) for i in range(4))) for j in range(4)]
    conjugation = fmpz_mat([[1, 0, 0, 0], [0, -1, 0, 0],
                            [0, 0, -1, 0], [0, 0, 0, -1]])
    two = []
    for a in relatives:
        numerator = 0
        for i, left in enumerate(axes):
            for j, right in enumerate(axes):
                bell = left * conjugation * right * conjugation
                weight = (1 if i == 0 else 2) * (1 if j == 0 else 2)
                numerator += weight * trace4(bell.transpose() * a * bell * a.transpose())
        two.append(Fraction(numerator, 49 * 4 * 16**2))
    assert two[0] == 1 and Counter(map(abs, two[1:])) == {Fraction(1, 7): 14, Fraction(1, 49): 49}
    for overlap in (max(map(abs, one[1:])), max(map(abs, two[1:]))):
        success = 1 / (1 + overlap**2)
        print(f"maximum overlap {overlap}: compulsory origin test {success}, "
              f"unambiguous nonzero click {1-overlap**2}")
    # One-sided overlaps only depend on the Hamming distance of the sign
    # triples. Compare the full two-sided Gram table and its frame spectrum.
    for values, single, scale, dim in ((one, (2, 1, 0, -1), 4, 16),
                                       (two, (7, 1, -1, 1), 49, 49)):
        row = [single[(i//8).bit_count()] * single[(i%8).bit_count()] for i in range(64)]
        assert values == [Fraction(n, scale) for n in row]
        frame = fmpz_mat([[row[i ^ j] for j in range(64)] for i in range(64)])
        assert frame.rank() == dim and dim * (frame * frame) == 64 * scale * frame
    # Each of the following rank-one effects has the displayed support in
    # one sign cube. Tensoring the two sides squares the list size.
    sign_rows = [(1, *s) for s in product((1, -1), repeat=3)]
    one_basis = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]
    for effect in one_basis:
        assert sum(sum(a*b for a, b in zip(effect, row)) != 0 for row in sign_rows) == 4
    parity = [(-1)**i.bit_count() for i in range(8)]
    simplex = fmpz_mat([[parity[i] * parity[j] * (7, 1, -1, 1)[(i ^ j).bit_count()]
                         for j in range(8)] for i in range(8)])
    for a, b in combinations(range(8), 2):
        assert {i for i in range(8) if simplex[a, i] != simplex[b, i]} == {a, b}
    print("0, 1, 2, 3 queries: best name guesses 1/64, 1/4, 49/64, 1; "
          "minimum guaranteed list sizes 64, 16, 4, 1")


def check_reference_clock(gates, terminals, identity):
    # gates hold 4U and the three-frame terminal table holds 64g.
    # Keep every product at the common scale 4, including its sign.
    unit = 4 * identity

    def multiply(left, right):
        return (left * right) / 4

    group = {tuple((g / 16).entries()) for g in terminals}
    orders = Counter()
    for g in terminals:
        g = g / 16
        power = unit
        order = None
        for exponent in range(1, 13):
            power = multiply(g, power)
            if exponent == 6:
                assert power in (unit, -unit)
            if order is None and power == unit:
                order = exponent
        assert power == unit
        orders[order] += 1
    assert orders == {1: 1, 2: 19, 3: 80, 4: 12, 6: 80, 12: 96}

    word = (21, 41, 28, 52, 55, 47, 50, 58, 27, 42, 54, 7,
            51, 4, 25, 45, 34, 33, 10, 25, 42, 48, 47, 44)
    terminal = inverse_zero_power = unit
    visited = []
    for t in range(288):
        # Appending a zero leaves H_t = U_0^(-t) g_t unchanged.
        adjusted = multiply(inverse_zero_power, terminal)
        visited.append(tuple(adjusted.entries()))
        terminal = multiply(gates[word[t % len(word)]], terminal)
        inverse_zero_power = multiply(gates[0].transpose(), inverse_zero_power)
    assert terminal == inverse_zero_power == unit
    assert set(visited) == group and len(group) == 288
    assert all(second == tuple(-x for x in first)
               for first, second in zip(visited[:144], visited[144:]))
    # Ignoring the global sign identifies equal physical channels.
    channels = {min(key, tuple(-x for x in key)) for key in visited[:144]}
    assert len(channels) == len(word) * 6 == 144
    # If the input word has period p and one-block product B, then
    # H_(t+p) = U_0^(-p) H_t B. Both factors have order dividing 12,
    # so each input phase sees at most 12 adjusted signed terminals.
    assert len(word) * 12 == len(group)
    print("Shortest physical reference word: 24 gates visit all 288 adjusted "
          "signed terminals before returning, with a worst wait of 287 zero frames")

    check_paired_power_clock(gates, visited, group, unit)


def label_addresses(gates, sentinel):
    addresses = [sentinel] * 3
    for gate in gates:
        for digit in (gate // 16, gate // 4 % 4, gate % 4):
            for label in range(3):
                rotated = 3 if digit == 3 else (digit + label) % 3
                addresses[label] = 4 * addresses[label] + rotated
    return addresses


def check_smaller_pair_moduli(indices, identity_id):
    # Two identity triples followed by zeros share H_0 at both cubic samples.
    block = 64**3
    triples = [label_addresses((w // 4096, w // 64 % 64, w % 64), 0)
               for w, index in enumerate(indices) if index == identity_id]
    pending = set(range(3, 45, 2))
    powers = {m: [pow(64, j**3 - 6, 3*m) for j in (576, 579)] for m in pending}
    for left, right in product(triples, repeat=2):
        q, x, y = [block**2 + block*a + b for a, b in zip(left, right)]
        if q % 9:
            continue
        for m in tuple(pending):
            # 3F_e^k(w)+e = (3w+e)64^k. Each slot must have an obstructed label.
            if all(((3*x + 1)*power - 1) % (3*m) == 0 or
                   ((3*y + 2)*power - 2) % (3*m) == 0 for power in powers[m]):
                pending.remove(m)
        if not pending:
            break
    assert not pending, pending
    print("All 21 smaller odd moduli miss a compatible signed-identity word "
          "at both cubic samples 576 and 579")


def check_paired_power_clock(gates, clock, three_gate_products, unit):
    """Replay paired exact-power samples and their two companion residue tests."""
    def advance(terminal, gate, count):
        for _ in range(count):
            terminal = gate * terminal / 4
        return terminal

    # The physical reference uses zeros and a three-gate bridge between powers.
    # Bridge products in three_gate_products have the same scale 4 as terminal.
    for exponent in (2, 3, 6, 9):
        previous_depth = 0
        previous = unit
        for j in range(1, 578):
            slot = j % 576
            phase = 3 * (slot // 6) + slot % 3
            adjusted = fmpz_mat(4, 4, clock[phase])
            depth = j**exponent
            target = advance(adjusted, gates[0], depth % 3)
            if j == 1:
                assert target == gates[21]
            else:
                padded = advance(previous, gates[0], (depth - previous_depth - 3) % 3)
                bridge = target * padded.transpose() / 4
                assert tuple(bridge.entries()) in three_gate_products
                assert bridge * padded / 4 == target
            assert ((j + 3)**exponent - depth) % 6 == 3
            assert ((j + 576)**exponent - depth) % 6 == 0
            previous, previous_depth = target, depth

    def companion(w, label, frames):
        for _ in range(frames):
            w = (64 * w + 21 * label) % 45
        return w

    compatible = [(x, y) for x, y in product(range(45), repeat=2)
                  if (4*x + 7*y) % 9 == 3]
    assert len(compatible) == 225
    first_blocked = 0
    for x, y in compatible:
        assert (companion(x, 1, 6), companion(y, 2, 6)) == (x, y)
        if x == 0 or y == 0:
            first_blocked += 1
            assert companion(x, 1, 3) and companion(y, 2, 3)
    assert first_blocked == 10

    # Read the four actual gates from the same sentinel under all three labels.
    sample_word = (0, 15, 43, 40)
    words = label_addresses(sample_word, 1)
    terminal = unit
    for gate in sample_word:
        terminal = advance(terminal, gates[gate], 1)
    assert words == [16841448, 22409409, 27981270]
    assert tuple(advance(terminal, gates[0], (-4) % 3).entries()) == clock[2]
    assert [w % 45 for w in words] == [18, 39, 0]
    gap = 5**2 - 2**2
    assert advance(terminal, gates[0], gap % 3) == terminal
    assert [companion(w, label, gap) for label, w in enumerate(words)] == [27, 12, 27]
    q = fmpz(words[0])
    margin = arb.const_euler().exp() * arb(q).log().log() - arb(q.divisor_sigma(1)) / q
    assert arb("1.93454") < margin < arb("1.93456")
    # At the chosen square 25 the integer already passes the monotonicity test.
    # Check the next sampled endpoint via its logarithm and the divisor-ratio
    # saturation bound, without expanding the integer at square 581**2.
    odd = q // (q & -q)
    start = q * 64**gap
    bits = start.bit_length() - 1
    assert 6 * (start // odd) >= (bits + 2) * (bits + 7)
    last_depth = (5 + 576)**2
    log_endpoint = arb(q).log() + (last_depth - 4) * arb(64).log()
    lower_margin = arb.const_euler().exp() * log_endpoint.log() - 2 * arb(odd.divisor_sigma(1)) / odd
    assert lower_margin > 0
    print("576 power samples: 288 signed pairs, all 225 compatible residue pairs "
          "pass at one slot, 10 require the second, and both tested endpoint margins are positive")


def check_phase_readers(gates):
    # Trace the actual zero-gate orbit on the three quaternion basis axes.
    axes = [fmpz_mat([[int(i == j)] for i in range(4)]) for j in (1, 2, 3)]
    for a, b in zip(axes, axes[1:] + axes[:1]):
        assert gates[0] * a == 4 * b
    for q, period in [(262144, 1), (478170, 330)]:
        odd = q // (q & -q)
        residue = 1 % odd
        orbit = []
        while residue not in orbit:
            orbit.append(residue)
            residue = (64 * residue) % odd
        assert residue == orbit[0] and len(orbit) == period
        cycle = lcm(3, period)
        conditional_size = period // gcd(3, period)
        for phase in range(3):
            targets = {k % period for k in range(phase, cycle, 3)}
            assert len(targets) == conditional_size
        for dimension in sorted({1, 8, conditional_size}):
            width = min(dimension, conditional_size)
            # Character differences have nonzero frequencies modulo R, so
            # summing over the R possible times kills each off-diagonal.
            step = 3 // gcd(3, period)
            assert all(step * gap % conditional_size for gap in range(1, width))
            probability = Fraction(width, conditional_size)
            print(f"q={q}, period {period}, operator plus {dimension} states: {probability}")
    # For the single-qubit readout, the symmetric Bloch POVM effects point
    # along each axis after subtracting their common (1,1,1)/3 component.
    # Their unit vectors sum to zero, and each correct dot product is
    # sqrt(2/3). All distinct signal-state fidelities equal 1/2.
    centroid = (Fraction(1, 3),) * 3
    signals = [tuple(int(i == j) for i in range(3)) for j in range(3)]
    directions = [tuple(x - y for x, y in zip(axis, centroid)) for axis in signals]
    assert all(sum(vector[j] for vector in directions) == 0 for j in range(3))
    for axis, vector in zip(signals, directions):
        assert sum(x*x for x in vector) == sum(x*y for x, y in zip(axis, vector)) == Fraction(2, 3)
    for first in signals:
        for second in signals:
            dot = sum(x*y for x, y in zip(first, second))
            assert Fraction(1 + dot, 2) == (1 if first == second else Fraction(1, 2))
    # The primal POVM and its dual bound use the same distance from the
    # centroid. The nonzero overlaps force distinct auxiliary supports
    # for every pair of depths when perfect recovery is required.
    p = (1 + (arb(2) / 3).sqrt()) / 330
    print(f"q=478170, one Bloch qubit: {p.str(18)}, "
          "perfect independent auxiliary dimensions 110 (operator) and 330 (qubit)")


def main():
    ctx.prec = 192
    wide = dictionary["candidates"]()
    lower = dictionary["LOWER"]
    tight = set()
    for q in wide:
        odd = fmpz(q // (q & -q))
        if 2 * odd.divisor_sigma(1) * lower.denominator >= lower.numerator * odd:
            tight.add(q)

    gates = scaled_gates()
    check_zero_label_probe(gates)
    identity = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    # Keep an operator index for successive digits in sentinel-address order.
    matrices = [identity]
    indices = [0]
    for expected in (64, 287, 288):
        unique = {}
        next_matrices = []
        transitions = []
        for old in matrices:
            row = []
            for gate in gates:
                matrix = gate * old
                key = tuple(matrix.entries())
                if key not in unique:
                    unique[key] = len(next_matrices)
                    next_matrices.append(matrix)
                row.append(unique[key])
            transitions.append(row)
        matrices = next_matrices
        indices = [new for old in indices for new in transitions[old]]
        assert len(matrices) == expected

    x = dictionary["X"]
    assert len(indices) == x == 64**3
    totals = Counter(indices)
    check_reference_clock(gates, matrices, identity)
    identity_id = matrices.index(64 * identity)
    assert totals[identity_id] == 640 and indices[0] == identity_id
    check_smaller_pair_moduli(indices, identity_id)
    for table, expected_size, occupied in [(wide, 1024, 269), (tight, 54, 42)]:
        hits = Counter(indices[q - x] for q in table)
        assert len(table) == expected_size and len(hits) == occupied
        assert all(count < totals[operator] for operator, count in hits.items())
        assert {q for q in table if indices[q - x] == identity_id} == {478170}
        print(f"{expected_size} parents occupy {occupied} signed operators; "
              f"all {occupied} also contain off-table parents")
    assert 478170 == x + 52 * 64**2 + 47 * 64 + 26
    for digits in [(0, 0, 0), (52, 47, 26)]:
        # 64 times the real unit is an integer payload admitted at every step.
        payload = fmpz_mat([[64], [0], [0], [0]])
        for digit in digits:
            raw = gates[digit] * payload
            assert all(value % 4 == 0 for value in raw.entries())
            payload = fmpz_mat(4, 1, [value // 4 for value in raw.entries()])
        assert list(payload.entries()) == [64, 0, 0, 0]
    certify_minimum(262144, 0)
    certify_minimum(478170, 1)
    check_phase_readers(gates)
    check_same_identity_depths(gates)
    check_first_identity_gaps()
    check_first_score_split()
    depths = check_constant_words(indices)
    check_parallel_probes(gates, depths)
    check_two_query_dual(gates, depths)
    check_hoggar_labels()
    check_real_labels()
    check_constant_word_transition(gates)
    check_depth_four(gates)
    check_origin_tolerance(gates)


if __name__ == "__main__":
    main()
