"""Check exact parity bounds on signed complex and quaternion product Grams."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


HERALD = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))
TABLE = HERALD["OCTONION_TABLE"]

# Columns e5,e6 of MonsterTwistedOctonionNorm.mul in the same convention.
OCTONION_EXTENSION = ((6, 7), (-5, -8), (8, -5), (-7, 6), (2, 3))


def signed_blocks(rows, width):
    """Return the signed output label for each input pair."""
    if rows == 2:
        left = (0, 1)
        full = (0, 1)
        tail = (0,)
    else:
        left = (1, 2, 3) if rows == 3 else tuple(range(4))
        full = (0, 1, 2, 3)
        tail = (1, 2, 3) if width % 4 == 3 else (0,)
    blocks = [full] * (width // len(full))
    if width % len(full):
        assert len(tail) == width % len(full)
        blocks.append(tail)

    columns = {}
    offset = 0
    for block, right in enumerate(blocks):
        for row, col in product(range(rows), range(len(right))):
            entry = TABLE[left[row]][right[col]]
            columns[row, offset + col] = ((block, abs(entry)), 1 if entry > 0 else -1)
        offset += len(right)
    assert offset == width
    return columns


def check_fixture(rows, width, expected, columns=None, spectrum=None):
    if columns is None:
        columns = signed_blocks(rows, width)
    cells = tuple(product(range(rows), range(width)))
    assert len(columns) == rows * width

    def gram(first, second):
        label, sign = columns[first]
        other_label, other_sign = columns[second]
        return sign * other_sign if label == other_label else 0

    for (i, j), (k, ell) in product(cells, repeat=2):
        # Exact real flatness by cancellation under the second-factor
        # transpose. Positivity follows from the signed column factor.
        assert gram((i, j), (k, ell)) + gram((i, ell), (k, j)) == 2*(i == k and j == ell)
    counts = Counter(label for label, sign in columns.values())
    eigenvalues = sorted(counts.values(), reverse=True)
    assert sum(eigenvalues) == rows * width
    assert sum(eigenvalues[:width]) == expected
    if spectrum is not None:
        assert eigenvalues == spectrum


def check_equality_fixtures():
    check_fixture(4, 3, 9, spectrum=[3]*4)
    check_fixture(4, 5, 17, spectrum=[4]*4 + [1]*4)
    octonion = [base + extra for base, extra in zip(TABLE, OCTONION_EXTENSION, strict=True)]
    columns = {}
    for i, j in product(range(5), range(7)):
        entry = octonion[i][j]
        columns[i, j] = ((0, abs(entry)), 1 if entry > 0 else -1)
    check_fixture(5, 7, 31, columns, [5]*3 + [4]*5)

    columns = signed_blocks(4, 3)
    columns.update({(4, j): ((1, j), 1) for j in range(3)})
    check_fixture(5, 3, 9, columns, [3]*4 + [1]*3)


def check_five_by_five_gap():
    columns = {}
    for i, j in product(range(5), repeat=2):
        entry = TABLE[i][j]
        columns[i, j] = ((0, abs(entry)), 1 if entry > 0 else -1)
    check_fixture(5, 5, 19, columns, [5, 4, 4, 4, 2, 2, 2, 2])

    bound = Fraction(58, 3)
    half = Fraction(1, 2)
    # The degree-two identity is determined by these three rational values.
    for d in (0, half, 1):
        assert (1-d)**2 + d == Fraction(3, 4) + (d-half)**2
    # Each affine remainder is determined by two exact values.
    for delta in (0, 1):
        assert bound - (19 + Fraction(delta, 3)) == Fraction(1-delta, 3)
    for delta in (1, 5):
        assert bound - (22 - Fraction(8*delta, 3)) == Fraction(8*(delta-1), 3)
    assert 21 - bound == Fraction(5, 3)
    print("PASS five-by-five octonion lower bound 19 and deficit ceiling 58/3.")


def check_psd_completion_estimate():
    # Nonnegative rational points on the unit circle give exact d_i roots.
    points = [
        (1, 0),
        (0, 1),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
    ]
    for (p_i, s_i), (p_j, s_j) in product(points, repeat=2):
        d_i, d_j = 1-p_i**2, 1-p_j**2
        assert (d_i, d_j) == (s_i**2, s_j**2)
        a, c = p_i*p_j, s_i*s_j
        weight = Fraction((1-p_i)*(1+p_j) + c, 2)
        additive = Fraction(d_i + d_j + p_j - p_i, 2)
        assert weight == additive + Fraction((c-a)*(1-a-c), 2)
        assert c**2-a**2 == d_i+d_j-1

    eighth = Fraction(1, 8)
    ceiling = Fraction(305, 16)
    for r in (0, eighth, Fraction(1, 3)):
        assert 19+r-4*r*r == ceiling-4*(r-eighth)**2
    assert 5*Fraction(19, 5) == 19
    assert ceiling < Fraction(58, 3)
    print("PASS PSD completion weight identity and five-by-five ceiling 305/16.")


def check_fourth_eigenvalue_rigidity_controls():
    first = ((0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
    second = ((0, 0, -1, 0), (0, 0, 0, 1), (1, 0, 0, 0), (0, -1, 0, 0))

    def entry(left, right, i, j):
        return sum(left[i][k] * right[k][j] for k in range(4))

    for matrix in (first, second):
        for i, j in product(range(4), repeat=2):
            assert matrix[i][j] == -matrix[j][i]
            assert entry(matrix, matrix, i, j) == -(i == j)
    for i, j in product(range(4), repeat=2):
        assert entry(first, second, i, j) == -entry(second, first, i, j)

    # The mixed branch can occur for a single transverse direction.
    # These nine input pairs determine each bivariate quadratic identity.
    reference = tuple(tuple(int(i == j and i < 4) for j in range(5)) for i in range(5))
    mixed = ((0, -1, 0, 0, 0), (1, 0, 0, 0, 0), (0, 0, 0, 0, 1),
             (0, 0, 0, 0, 0), (0, 0, 0, 1, 0))
    for a, b in product((-1, 0, 1), repeat=2):
        pencil = tuple(tuple(a * p + b * q for p, q in zip(row_p, row_q, strict=True))
                       for row_p, row_q in zip(reference, mixed, strict=True))
        vector = (0, 0, b, 0, -a)
        for i, j in product(range(5), repeat=2):
            deficit = (a*a + b*b) * (i == j) - sum(row[i] * row[j] for row in pencil)
            assert deficit == vector[i] * vector[j]
    print("PASS fourth-eigenvalue rigidity controls and exact mixed branch.")



if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    for width in range(1, 14, 2):
        for rows in (2, 3, 4):
            check_fixture(rows, width, (width - 1)*rows + 1)
    for width in range(2, 14, 2):
        check_fixture(2, width, 2*width)
    check_equality_fixtures()
    print("PASS exact sharp odd-width spectra for two through four rows, five-row edge cases, and even-width complex spectra")
    check_five_by_five_gap()
    check_psd_completion_estimate()
    check_fourth_eigenvalue_rigidity_controls()
