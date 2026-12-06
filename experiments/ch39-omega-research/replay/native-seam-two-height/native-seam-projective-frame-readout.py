"""Check the literal gate axes and reconstruct frames from acute overlaps."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return y * c - z * b, z * a - x * c, x * b - y * a


def main():
    source = run_path(str(Path(__file__).with_name("seam-literal-turn-fibres.py")))
    gates, halves = (source[name] for name in ("LETTERS", "HURWITZ_HALVES"))
    multiply, conjugate, dot = (source[name] for name in ("multiply", "conjugate", "dot"))
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    all_axes = {tuple(sign * x for x in axis) for axis in basis for sign in (-1, 1)}
    transverse = all_axes - {basis[0], (-1, 0, 0)}

    def rotate(state, vector):
        return multiply(multiply(state, (0, *vector)), conjugate(state))[1:]

    def transported_axis(state):
        norm_squared = dot(state, state)
        return tuple(Fraction(x, norm_squared) for x in rotate(conjugate(state), basis[0]))

    first_axes = {letter: transported_axis(letter) for letter in halves}
    second_axes = {(first, second): transported_axis(multiply(second, first))
                   for first, second in product(halves, repeat=2)}
    assert {(first_axes[left], first_axes[right]) for left, right in gates} == set(
        product(transverse, repeat=2)
    )
    words = {}
    for first_address, (first_left, first_right) in enumerate(gates):
        for second_address, (second_left, second_right) in enumerate(gates):
            axes = second_axes[first_left, second_left], second_axes[first_right, second_right]
            words.setdefault(axes, (first_address, second_address))
    assert words.keys() == set(product(all_axes, repeat=2))
    positive_words = tuple(words[row, column] for row in basis for column in basis[:2])
    negative_words = tuple(words[row, tuple(-x for x in column)]
                           for row in basis for column in basis[:2])

    entries = tuple(product(range(3), repeat=2))
    supports = [set(enumerate(permutation)) for permutation in permutations(range(3))]
    assert all(min(len(set(samples) & support) for support in supports) <= 1
               for samples in combinations(entries, 5))

    def apply(state, address):
        left, right = gates[address]
        numerator = multiply(multiply(left, state), conjugate(right))
        assert all(x % 4 == 0 for x in numerator)
        return tuple(x // 4 for x in numerator)

    def height(state):
        return Fraction(rotate(state, basis[0])[0], dot(state, state))

    short = (2, 1, 1, 0)
    other = (2, 1, -1, 0)
    assert height(short) == height(other)
    assert all(height(apply(short, address)) == height(apply(other, address))
               for address in range(len(gates)))
    paths = [(state, apply(state, 0), apply(apply(state, 0), 22))
             for state in (short, other)]
    assert [tuple(dot(a, b) for a, b in zip(path, path[1:])) for path in paths] == [(5, 4), (3, 4)]
    assert all(dot(vertex, vertex) == 6 for path in paths for vertex in path)
    assert [height(path[-1]) for path in paths] == [Fraction(2, 3), Fraction(-2, 3)]

    right_directions = ((1, 1, 1), (1, 1, -1))
    left_directions = tuple((1, y, z) for y, z in product((-1, 1), repeat=2))
    assert all(abs(dot(a, cross(b, c))) == 4
               for a, b, c in combinations(left_directions, 3))
    addresses = {gate: index for index, gate in enumerate(gates)}

    def reconstruct_image(state, right):
        norm_squared = dot(state, state)
        rows, responses = [], []
        well_inside = 0
        for direction in left_directions:
            signed_overlaps = []
            for sign in (-1, 1):
                left = tuple(sign * x for x in direction)
                address = addresses[((1, *left), (1, *right))]
                overlap = Fraction(dot(state, apply(state, address)), norm_squared)
                assert 4 * overlap == 1 + Fraction(dot(left, rotate(state, right)), norm_squared)
                signed_overlaps.append((sign, overlap))
            assert sum(overlap for _, overlap in signed_overlaps) == Fraction(1, 2)
            sign, overlap = max(signed_overlaps, key=lambda item: item[1])
            if overlap == 1:
                continue
            assert Fraction(1, 4) <= overlap < 1
            if (4 * overlap - 1)**2 <= 6:
                well_inside += 1
            rows.append(direction)
            responses.append(sign * (4 * overlap - 1))
        assert well_inside >= 3
        first, second, third = rows[:3]
        normal_vectors = (cross(second, third), cross(third, first), cross(first, second))
        denominator = dot(first, normal_vectors[0])
        numerators = tuple(sum(response * vector[i]
                               for response, vector in zip(responses[:3], normal_vectors))
                           for i in range(3))
        return tuple(value / denominator for value in numerators), len(rows)

    direction_basis = (*right_directions, cross(*right_directions))
    counts = Counter()
    for state in product(range(-2, 3), repeat=4):
        if not any(state) or sum(state) % 2:
            continue
        images = []
        for right in right_directions:
            image, available_pairs = reconstruct_image(state, right)
            counts[available_pairs] += 1
            images.append(image)
        images.append(cross(*images))
        expected = [tuple(Fraction(x, dot(state, state)) for x in rotate(state, vector))
                    for vector in direction_basis]
        assert images == expected
        raw_entries = tuple(Fraction(rotate(state, column)[row], dot(state, state))
                            for row in range(3) for column in basis[:2])
        for expected_entry, positive, negative in zip(raw_entries, positive_words, negative_words):
            assert height(apply(apply(state, positive[0]), positive[1])) == expected_entry
            assert height(apply(apply(state, negative[0]), negative[1])) == -expected_entry
    assert sum(counts.values()) == 624 and counts[3] > 0
    print("PASS: all signed axes at depth two, four transverse axes at depth one.")
    print(f"PASS: six fixed raw readings are optimal. Words {positive_words}.")
    print(f"Verified opposite signs at words {negative_words}.")
    print("PASS: integer witness shares all first scalar readings, then reaches heights ±2/3.")
    print(f"PASS: exact acute clock reconstruction on 312 integer spinors. Pair counts {dict(sorted(counts.items()))}.")


if __name__ == "__main__":
    main()
