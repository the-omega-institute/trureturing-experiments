"""Enumerate the native signed Hurwitz operators and their Robin-table members."""

from collections import Counter
from itertools import product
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


if __name__ == "__main__":
    main()
