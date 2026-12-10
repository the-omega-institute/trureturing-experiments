"""Check exact parity bounds on signed complex and quaternion product Grams."""

from collections import Counter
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
