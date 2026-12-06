"""Classify full axial resolution for every two-hidden-phase sign prefix through 512."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
EXPECTED_GAPS = {
    (1, 4): (181, 206),
    (1, 5): (142, 206),
    (2, 4): (181, 206),
    (2, 11): (151, 279),
    (3, 4): (181, 206),
    (3, 7): (168, 206),
    (3, 11): (142, 244),
    (4, 5): (181, 206),
    (4, 6): (181, 206),
    (4, 7): (181, 206),
    (4, 8): (181, 206),
    (4, 9): (181, 206),
    (4, 10): (181, 206),
    (4, 11): (181, 244),
    (4, 12): (181, 206),
    (5, 10): (142, 206),
    (6, 11): (142, 244),
    (8, 11): (197, 244),
    (9, 10): (174, 206),
}


def sign_words():
    ctx.prec = 160
    logs = [arb(p).log() for p in PRIMES]
    words = []
    for zero in acb.zeta_zeros(1, 512):
        assert zero.real == arb(1) / 2
        phase_cosines = [(zero.imag * logarithm).cos() for logarithm in logs]
        assert all(not value.contains(0) for value in phase_cosines)
        words.append(tuple(1 if value > 0 else -1 for value in phase_cosines))
    assert len(words) == 512
    return words


def main():
    path = Path(__file__).with_name("matched-return-one-hidden-phase.py")
    lookup = run_path(str(path))["normalized_row"]
    rows = {word: lookup(word) for word in product((-1, 1), repeat=len(PRIMES))}
    # R/d < 3/50 makes 2z the unique maximal absolute row on the x-meridian.
    assert 1 - Fraction(405317, 30313442) > Fraction(2491, 2509)**2
    for x, y, z in rows.values():
        if abs(z) == 2:
            assert x == y == 0
        else:
            assert Fraction(abs(z)) + Fraction(3, 50) * abs(x) < 2

    diameter_squares = {1: Counter(), 2: Counter()}
    for hidden_size, found in diameter_squares.items():
        for hidden in combinations(range(len(PRIMES)), hidden_size):
            groups = {}
            visible = [i for i in range(len(PRIMES)) if i not in hidden]
            for word, native in rows.items():
                key = tuple(word[i] for i in visible)
                groups.setdefault(key, []).append(native)
            diameter_squared = max(
                sum((x - y) ** 2 for x, y in zip(left, right))
                for completions in groups.values()
                for left, right in combinations(completions, 2)
            )
            found[diameter_squared] += 1
    assert diameter_squares[1] == Counter({3: 12})
    assert set(diameter_squares[2]) == {8, 9, 12}
    print(f"Conditional diameter squares for two hidden phases: {dict(sorted(diameter_squares[2].items()))}")

    words = sign_words()
    full_counts = Counter()
    for first, second in combinations(range(len(PRIMES)), 2):
        cells = {}
        pure_axial = set()
        missing = []
        for prefix, word in enumerate(words, 1):
            key = word[:first] + word[first+1:second] + word[second+1:]
            count, axial_total = cells.get(key, (0, 0))
            count += 1
            axial_total += rows[word][2]
            cells[key] = count, axial_total
            if abs(axial_total) == 2 * count:
                pure_axial.add(key)
            else:
                pure_axial.discard(key)
            if pure_axial:
                full_counts[prefix] += 1
            elif prefix >= 142:
                missing.append(prefix)

        gap = EXPECTED_GAPS.get((first + 1, second + 1))
        assert missing == (list(range(gap[0], gap[1] + 1)) if gap else [])
        if gap:
            print(f"Hidden primes {PRIMES[first]:2d}, {PRIMES[second]:2d}: below full radius in {gap[0]}–{gap[1]}")
    assert all(full_counts[prefix] == 0 for prefix in range(1, 142))
    assert full_counts[142] == 62 and full_counts[279] == 65
    assert all(full_counts[prefix] == 66 for prefix in range(280, 513))
    print("Verified all 33,792 two-phase gap decisions across the first 512 actual zeros.")


if __name__ == "__main__":
    main()
