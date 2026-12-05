"""Enumerate the native signed Hurwitz operators and their Robin-table members."""

from collections import Counter
from fractions import Fraction
from itertools import product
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


def certify_minimum(q, expected_k):
    c = arb.const_euler().exp()
    odd = fmpz(q // (q & -q))
    saturation = 2 * arb(odd.divisor_sigma(1)) / odd
    n = fmpz(q)
    margins = []
    for k in range(expected_k + 1):
        margins.append(c * arb(n).log().log() - arb(n.divisor_sigma(1)) / n)
        n *= 64
    lowest = margins[-1]
    # From the next integer onward the logarithmic term increases and
    # the divisor ratio is always strictly smaller than saturation.
    assert c * arb(n).log().log() - saturation > lowest
    assert lowest > 0 and all(other > lowest for other in margins[:-1])
    print(f"q={q}, unique minimizing k={expected_k}, margin {lowest.str(18)}")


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


if __name__ == "__main__":
    main()
