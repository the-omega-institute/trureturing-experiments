"""Enumerate the extremal conditional native rows for one hidden prime sign."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

hamilton = run_path(str(Path(__file__).with_name("matched-return-odd-zero.py")))["hamilton"]


def normalized_row(signs):
    a, b, c, d = [(1, *signs[j:j + 3]) for j in (0, 3, 6, 9)]
    left, right = hamilton(c, a), hamilton(d, b)
    numerator = [-(left[0] * y + right[0] * x) for x, y in zip(left[1:], right[1:])]
    assert all(value % 8 == 0 for value in numerator)
    return tuple(value // 8 for value in numerator)


def main():
    signs = tuple(product((-1, 1), repeat=12))
    rows = {word: normalized_row(word) for word in signs}
    counts = Counter(rows.values())
    for coordinate in range(3):
        for sign in (-2, 2):
            axis = tuple(sign if j == coordinate else 0 for j in range(3))
            assert counts[axis] == 64

    expected_horizontal = {(0, 0)} | set(product((-1, 1), repeat=2))
    for hidden in range(12):
        doubled_means = set()
        for word in signs:
            if word[hidden] != -1:
                continue
            opposite = word[:hidden] + (1,) + word[hidden + 1:]
            low, high = rows[word], rows[opposite]
            assert not (abs(low[2]) == abs(high[2]) == 2)
            doubled_means.add(tuple(a + b for a, b in zip(low, high)))
        assert max(abs(row[2]) for row in doubled_means) == 3
        positive_top = {row[:2] for row in doubled_means if row[2] == 3}
        negative_top = {tuple(-v for v in row[:2]) for row in doubled_means if row[2] == -3}
        assert positive_top | negative_top == expected_horizontal
        assert max(max(map(abs, row[:2])) for row in doubled_means) <= 4
        print(f"Hidden coordinate {hidden + 1}: doubled positive axial rows {sorted(positive_top | negative_top)}")


if __name__ == "__main__":
    main()
