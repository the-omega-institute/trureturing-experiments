"""Verify the exact fixed probe budget for the extended height quotient."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from runpy import run_path


def witnesses():
    """Signed permutations and either sense of one rational plane rotation."""
    cosine, sine, denominator = 99, 20, 101
    assert cosine**2 + sine**2 == denominator**2
    for permutation in permutations(range(3)):
        inversions = sum(permutation[i] > permutation[j] for i, j in combinations(range(3), 2))
        for column_signs in product((-1, 1), repeat=3):
            if prod(column_signs) != (-1)**inversions:
                continue
            rows = tuple(tuple(column_signs[j] * (i == permutation[j]) for j in range(3))
                         for i in range(3))
            yield 1, sum(rows, ())
            for i, j in combinations(range(3), 2):
                fixed = 3 - i - j
                for sense in (-1, 1):
                    moved = []
                    for row in rows:
                        result = [0, 0, 0]
                        result[i] = cosine * row[i] + sense * sine * row[j]
                        result[j] = -sense * sine * row[i] + cosine * row[j]
                        result[fixed] = denominator * row[fixed]
                        moved.extend(result)
                    yield denominator, tuple(moved)


def observation(numerator, denominator):
    """Refine the two known plateaus, retaining all values outside them."""
    if 5 * numerator <= -4 * denominator:
        return "bottom"
    if -denominator <= 5 * numerator <= 0:
        return "zero plateau"
    return Fraction(numerator, denominator)


def check_lower_bound():
    lower, upper = Fraction(1, 3), Fraction(2, 5)

    def cubic(u):
        return 2 * u**3 + u**2 + 2 * u - 1

    assert cubic(lower) < 0 < cubic(upper)
    radicand_ceiling = 34 - 16 * lower - 30 * lower**2
    radical_bound = Fraction(26, 5)
    assert radicand_ceiling < radical_bound**2
    assert 6 * upper**2 + upper + 2 + radical_bound < Fraction(44, 5)
    assert upper < Fraction(1, 2)

    frames = tuple(witnesses())
    assert len(frames) == len(set(frames)) == 168
    records = [tuple(observation(sign * value, denom) for value in entries for sign in (-1, 1))
               for denom, entries in frames]
    distinction_masks = {
        sum(1 << index for index, (a, b) in enumerate(zip(first, second)) if a != b)
        for first, second in combinations(records, 2)
    }
    minimal = []
    for mask in sorted(distinction_masks, key=int.bit_count):
        if not any((other & mask) == other for other in minimal):
            minimal.append(mask)
    assert len(minimal) == 186
    menus = 0
    for selection in combinations(range(18), 9):
        menu = sum(1 << index for index in selection)
        assert any(menu & mask == 0 for mask in minimal)
        menus += 1
    assert menus == 48_620
    print(f"PASS: {len(records)} rational frames exclude all {menus} nine-probe menus.")
    return records


def check_adaptive_bound(records):
    probe_partitions = []
    for probe in range(18):
        classes = defaultdict(int)
        for index, record in enumerate(records):
            classes[record[probe]] |= 1 << index
        probe_partitions.append(tuple(classes.values()))
    max_outcomes = max(map(len, probe_partitions))

    @cache
    def distinguish(states, depth):
        count = states.bit_count()
        if count == 1:
            return True
        if depth == 0 or count > max_outcomes**depth:
            return False
        partitions = set()
        for classes in probe_partitions:
            groups = tuple(sorted(states & mask for mask in classes if states & mask))
            if len(groups) > 1:
                partitions.add(groups)
        for groups in sorted(partitions, key=lambda part: max(group.bit_count() for group in part)):
            if all(distinguish(group, depth - 1)
                   for group in sorted(groups, key=int.bit_count, reverse=True)):
                return True
        return False

    full_pool = (1 << len(records)) - 1
    assert not distinguish(full_pool, 6)
    assert distinguish(full_pool, 7)
    print("PASS: the finite witness pool needs seven adaptive queries in the worst case.")


def check_words():
    registry = run_path(str(Path(__file__).with_name("seam-literal-turn-fibres.py")))
    gates, halves = (registry[name] for name in ("LETTERS", "HURWITZ_HALVES"))
    multiply, conjugate, dot = (registry[name] for name in ("multiply", "conjugate", "dot"))
    axis = registry["AXIS"]
    effective = {}
    for first, second in product(halves, repeat=2):
        unit = multiply(second, first)
        vector = multiply(multiply(conjugate(unit), axis), unit)[1:]
        effective[first, second] = tuple(Fraction(value, dot(unit, unit)) for value in vector)
    words = {}
    for first, (left1, right1) in enumerate(gates):
        for second, (left2, right2) in enumerate(gates):
            coordinate = effective[left1, left2], effective[right1, right2]
            words.setdefault(coordinate, (first, second))
    row_axes = ((1, 0, 0), (0, 1, 0))
    column_axes = (*row_axes, (0, 0, 1))
    probes = [words[row, tuple(sign * value for value in column)]
              for row, column in product(row_axes, column_axes[:2]) for sign in (1, -1)]
    probes.extend(words[row, column_axes[2]] for row in row_axes)
    assert len(set(probes)) == 10
    print(f"PASS: ten words expose both signs of the 2x2 block and two remaining heights. {probes}")


if __name__ == "__main__":
    check_adaptive_bound(check_lower_bound())
    check_words()
