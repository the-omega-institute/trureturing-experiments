"""Enumerate the native signed Hurwitz operators and their Robin-table members."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz, fmpz_mat


dictionary = run_path(str(Path(__file__).with_name("robin-ray-dictionaries.py")))


def left_matrix(q):
    w, i, j, k = q
    return fmpz_mat([[w, -i, -j, -k], [i, w, -k, j], [j, k, w, -i], [k, -j, i, w]])


def scaled_gates():
    # 2L_s, in the basis (1,i,j,k). Conjugation C turns L_v into right
    # multiplication by conjugate(v), so each matrix below is 4 T_(u,v).
    factors = [left_matrix((1, *signs)) for signs in product((1, -1), repeat=3)]
    conjugation = fmpz_mat([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    return [left * conjugation * right * conjugation for left in factors for right in factors]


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
    identity_id = matrices.index(64 * identity)
    assert totals[identity_id] == 640 and indices[0] == identity_id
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
    check_constant_words(indices)
    check_hoggar_labels()
    check_real_labels()
    check_constant_word_transition(gates)
    check_depth_four(gates)
    check_origin_tolerance(gates)


if __name__ == "__main__":
    main()
