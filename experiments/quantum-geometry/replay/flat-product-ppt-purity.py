"""Exact replay of PPT purity certificates for 3-by-3 and 5-by-5 flat Grams."""

from fractions import Fraction
from itertools import combinations, product


def skew_entry(axis, i, j):
    if len({axis, i, j}) < 3:
        return 0
    return 1 if (i - axis) % 3 == 1 else -1


def check_three_by_three_blocks():
    """Check every signed diagonal coefficient separately by linearity."""
    cells = tuple(product(range(3), repeat=2))
    for axis in range(3):
        i, k = sorted(set(range(3)) - {axis})
        diagonal = ((i, i), (k, k))
        off_diagonal = ((i, k), (k, i))
        expected = {
            diagonal: 1,
            diagonal[::-1]: 1,
            off_diagonal: -1,
            off_diagonal[::-1]: -1,
        }
        for (r, c), (s, d) in product(cells, repeat=2):
            actual = skew_entry(axis, r, s) * skew_entry(axis, c, d)
            assert actual == expected.get(((r, c), (s, d)), 0)


def conjugate_product(left, right):
    a, b = left
    c, d = right
    return a * c + b * d, b * c - a * d


def gram_from_rectangles(dimension, weights):
    cells = tuple(product(range(dimension), repeat=2))
    centered = dict.fromkeys(product(cells, repeat=2), 0)
    loads = dict.fromkeys(cells, 0)
    projectors = []
    for ((i, k), (j, l)), weight in weights.items():
        assert i != k and j != l and weight
        for cell in product((i, k), (j, l)):
            loads[cell] += abs(weight)
        positive = ((i, j), (k, l))
        negative = ((i, l), (k, j))
        centered[positive] += weight
        centered[positive[::-1]] += weight
        centered[negative] -= weight
        centered[negative[::-1]] -= weight
        sign = 1 if weight > 0 else -1
        for phase in (1, -1):
            # Gaussian integer coordinates of the unnormalized product vector.
            vector = {
                (i, j): (1, 0),
                (i, l): (0, -sign * phase),
                (k, j): (0, phase),
                (k, l): (sign, 0),
            }
            projectors.append((abs(Fraction(weight)) / 2, vector))

    for cell, load in loads.items():
        assert 0 <= load <= 1
        if load < 1:
            projectors.append((1 - load, {cell: (1, 0)}))

    raw = {key: value + int(key[0] == key[1]) for key, value in centered.items()}
    real = dict.fromkeys(raw, 0)
    imaginary = dict.fromkeys(raw, 0)
    for scale, vector in projectors:
        assert scale > 0
        for (first, left), (second, right) in product(vector.items(), repeat=2):
            re, im = conjugate_product(left, right)
            real[first, second] += scale * re
            imaginary[first, second] += scale * im
    assert real == raw
    assert all(value == 0 for value in imaginary.values())
    assert sum(raw[cell, cell] for cell in cells) == dimension**2
    return raw, projectors


def check_partial_transpose(dimension, weights, raw):
    transposed, _ = gram_from_rectangles(
        dimension, {pair: -weight for pair, weight in weights.items()}
    )
    for (i, j), (k, l) in raw:
        # This skew identity also cancels the centered real product quadratic form.
        assert transposed[(i, j), (k, l)] == raw[(i, l), (k, j)]
        assert transposed[(i, j), (k, l)] + raw[(i, j), (k, l)] == 2 * int(
            (i, j) == (k, l)
        )


def check_attaining_gram(dimension, weights, nonzero_spectrum, expected_purity):
    raw, projectors = gram_from_rectangles(dimension, weights)
    check_partial_transpose(dimension, weights, raw)
    eigenvalues = []
    for scale, vector in projectors:
        squared_norm = sum(conjugate_product(value, value)[0] for value in vector.values())
        eigenvalues.append(scale * squared_norm)
    for (_, left), (_, right) in combinations(projectors, 2):
        overlaps = [conjugate_product(left[cell], right[cell]) for cell in left.keys() & right.keys()]
        assert sum(re for re, _ in overlaps) == 0
        assert sum(im for _, im in overlaps) == 0
    assert sorted(eigenvalues) == nonzero_spectrum
    trace = dimension**2
    assert sum(eigenvalues) == trace
    assert sum(eigenvalue**2 for eigenvalue in eigenvalues) == sum(value**2 for value in raw.values())
    assert Fraction(sum(value**2 for value in raw.values()), trace**2) == expected_purity
    return raw


def five_cyclic_rectangles():
    return [((r, (r + 1) % 5), ((r + 2) % 5, (r + 4) % 5)) for r in range(5)]


def main():
    check_three_by_three_blocks()
    check_attaining_gram(3, {((1, 2), (1, 2)): 1}, [1] * 5 + [2] * 2, Fraction(13, 81))
    print("3-by-3 PPT witness purity: 13/81 (spectrum: 2 x 2, 1 x 5, 0 x 2)")

    rectangles = five_cyclic_rectangles()
    raw = check_attaining_gram(5, dict.fromkeys(rectangles, 1), [1] * 5 + [2] * 10, Fraction(9, 125))
    print("5-by-5 PPT witness purity: 9/125 (attaining the coordinate cell-budget bound)")
    print("5-by-5 complex separable witness: 10 projectors of weight 2/25 and 5 of weight 1/25")

    perturbed = dict.fromkeys(rectangles, Fraction(99, 100))
    perturbed[(0, 1), (0, 1)] = Fraction(-1, 100)
    nearby, _ = gram_from_rectangles(5, perturbed)
    check_partial_transpose(5, perturbed, nearby)
    deficit = 45 - sum(value**2 for value in nearby.values())
    distance_squared = sum((nearby[key] - raw[key])**2 for key in raw)
    assert deficit == Fraction(497, 1250) < Fraction(1, 2)
    assert distance_squared == Fraction(3, 1250) <= 5 * deficit**2
    print(f"5-by-5 rounding example: raw deficit {deficit}, squared Frobenius distance {distance_squared}")


if __name__ == "__main__":
    main()
