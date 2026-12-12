"""Compare direct finite density traces with ordered complex Bell transfers."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
import json
from math import isqrt, prod


@dataclass(frozen=True)
class Gaussian:
    real: int
    imag: int = 0

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __mul__(self, other):
        return Gaussian(
            self.real * other.real - self.imag * other.imag,
            self.real * other.imag + self.imag * other.real,
        )

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def norm_squared(self):
        return self.real**2 + self.imag**2


ZERO = Gaussian(0)
ONE = Gaussian(1)
IMAGINARY = Gaussian(0, 1)
BITS = range(2)


def matrix(*entries):
    a, b, c, d = (v if isinstance(v, Gaussian) else Gaussian(v) for v in entries)
    return ((a, b), (c, d))


IDENTITY = matrix(1, 0, 0, 1)
PALETTE = (
    IDENTITY,
    matrix(0, 1, 1, 0),
    matrix(1, 0, 0, IMAGINARY),
    matrix(3, -4, 4, 3),
    matrix(1, IMAGINARY, IMAGINARY, 1),
    matrix(2, Gaussian(1, 2), Gaussian(-1, 2), 2),
)


def transpose(label):
    return tuple(zip(*label))


def conjugate(label):
    return tuple(tuple(value.conjugate() for value in row) for row in label)


def multiply(left, right):
    return tuple(
        tuple(sum((left[a][t] * right[t][b] for t in BITS), ZERO) for b in BITS)
        for a in BITS
    )


def scale_squared(label):
    return sum(x.norm_squared() for x in label[0])


def ket_numerator(cover, bits):
    return prod(
        (label[bits[a]][bits[b]] for (a, b), label in cover.items()),
        start=ONE,
    )


def density_trace(tested, prepared):
    """Expand Tr(rho P) entry by entry in finite site coordinates."""
    sites = {site for edge in tested for site in edge}
    inside = {edge: label for edge, label in prepared.items() if set(edge) <= sites}
    boundary = sorted(sites - {site for edge in inside for site in edge})
    ordered_sites = sorted(sites)
    rows = []
    for values in product(BITS, repeat=len(sites)):
        bits = dict(zip(ordered_sites, values))
        prepared_amplitude = ket_numerator(inside, bits)
        tested_amplitude = ket_numerator(tested, bits)
        if prepared_amplitude != ZERO and tested_amplitude != ZERO:
            endpoint_bits = tuple(bits[v] for v in boundary)
            rows.append((endpoint_bits, prepared_amplitude * tested_amplitude.conjugate()))
    numerator = sum(
        (
            left * right.conjugate()
            for left_bits, left in rows
            for right_bits, right in rows
            if left_bits == right_bits
        ),
        ZERO,
    )
    denominator = 2 ** (len(tested) + len(inside) + len(boundary))
    denominator *= prod(scale_squared(label) for label in (*tested.values(), *inside.values()))
    assert numerator.imag == 0
    return Fraction(numerator.real, denominator)


def traverse(cover, a, b, reverse_rule):
    if a < b:
        return cover[(a, b)]
    label = cover[(b, a)]
    if reverse_rule == "identity":
        return label
    if reverse_rule == "adjoint":
        return conjugate(transpose(label))
    return transpose(label)


def transfer(vertices, colors, tested, prepared, *, reverse_rule="transpose",
             conjugate_test=True, conjugate_prepared=False, reverse_order=False):
    """Evaluate a supplied alternating traversal in its two-dimensional form."""
    cycles = vertices[0] == vertices[-1]
    factors = []
    for a, b, color in zip(vertices[:-1], vertices[1:], colors, strict=True):
        label = traverse(tested if color == "test" else prepared, a, b, reverse_rule)
        if (color == "test" and conjugate_test) or (color == "prep" and conjugate_prepared):
            label = conjugate(label)
        factors.append(label)
    word = IDENTITY
    for label in reversed(factors) if reverse_order else factors:
        word = multiply(word, label)
    scales = prod(scale_squared(label) for label in factors)
    if cycles:
        numerator = (word[0][0] + word[1][1]).norm_squared()
        return Fraction(numerator, scales * 2**len(colors))
    numerator = sum(x.norm_squared() for row in word for x in row)
    return Fraction(numerator, scales * 2 ** (len(colors) + 2))


def cycle_checks():
    traversal = (0, 1, 2, 3, 0)
    colors = ("test", "prep", "test", "prep")
    variants = {
        "skip_reverse_transpose": {"reverse_rule": "identity"},
        "use_reverse_adjoint": {"reverse_rule": "adjoint"},
        "omit_test_conjugation": {"conjugate_test": False},
        "add_prepared_conjugation": {"conjugate_prepared": True},
        "reverse_word_only": {"reverse_order": True},
    }
    false_cases = {}
    checks = 0
    for a, b, c, d in product(range(len(PALETTE)), repeat=4):
        tested = {(0, 1): PALETTE[a], (2, 3): PALETTE[b]}
        prepared = {(1, 2): PALETTE[c], (0, 3): PALETTE[d]}
        actual = density_trace(tested, prepared)
        assert 0 <= actual <= Fraction(1, 4)
        for t in range(4):
            vertices = traversal[t:4] + traversal[:t] + (traversal[t],)
            tags = colors[t:] + colors[:t]
            assert actual == transfer(vertices, tags, tested, prepared)
            assert actual == transfer(vertices[::-1], tags[::-1], tested, prepared)
        for error, options in variants.items():
            if error not in false_cases:
                wrong = transfer(traversal, colors, tested, prepared, **options)
                if actual != wrong:
                    false_cases[error] = {
                        "expected": str(actual),
                        "incorrect": str(wrong),
                        "test_01_test_23_prep_12_prep_03": [a, b, c, d],
                    }
        checks += 1
    assert false_cases.keys() == variants.keys()
    return {"complex_palette_cases": checks, "traversals_per_case": 8, "detected_errors": false_cases}


def shared_checks():
    cases = 0
    for tested_label, prepared_label in product(PALETTE, repeat=2):
        tested = {(0, 1): tested_label}
        prepared = {(0, 1): prepared_label}
        overlap = sum(
            (a.conjugate() * b for ra, rb in zip(tested_label, prepared_label)
             for a, b in zip(ra, rb)),
            ZERO,
        ).norm_squared()
        expected = Fraction(overlap, 4 * scale_squared(tested_label) * scale_squared(prepared_label))
        assert expected == density_trace(tested, prepared)
        assert expected == transfer((0, 1, 0), ("test", "prep"), tested, prepared)
        cases += 1
    return cases


def open_path_checks():
    rows = {}
    for pairs in range(1, 5):
        even_sites = tuple(range(0, 2 * pairs, 2))
        odd_sites = tuple(range(1, 2 * pairs, 2))
        sites = even_sites + odd_sites[::-1]
        colors = ("test", "prep") * (pairs - 1) + ("test",)
        for shift in range(len(PALETTE)):
            tested = {}
            prepared = {}
            for j, (a, b, color) in enumerate(zip(sites[:-1], sites[1:], colors, strict=True)):
                cover = tested if color == "test" else prepared
                cover[tuple(sorted((a, b)))] = PALETTE[(j + shift) % len(PALETTE)]
            # Distinct exterior partners give independent I/2 factors on both ends.
            prepared[(sites[0], 2 * pairs)] = PALETTE[(shift + 2) % len(PALETTE)]
            prepared[(sites[-1], 2 * pairs + 1)] = PALETTE[(shift + 4) % len(PALETTE)]
            expected = Fraction(1, 4**pairs)
            assert expected == density_trace(tested, prepared)
            assert expected == transfer(sites, colors, tested, prepared)
            assert expected == transfer(sites[::-1], colors[::-1], tested, prepared)
        rows[str(pairs)] = str(expected)
    return rows


def mixed_components_check():
    tested = {(0, 1): PALETTE[1], (2, 3): PALETTE[2], (4, 5): PALETTE[4], (6, 7): PALETTE[3]}
    prepared = {
        (0, 3): PALETTE[5],
        (1, 2): PALETTE[2],
        (4, 8): PALETTE[3],
        (5, 9): PALETTE[5],
        (6, 7): PALETTE[2],
    }
    cycle = transfer((0, 1, 2, 3, 0), ("test", "prep", "test", "prep"), tested, prepared)
    path = transfer((4, 5), ("test",), tested, prepared)
    shared = transfer((6, 7, 6), ("test", "prep"), tested, prepared)
    assert cycle * path * shared == density_trace(tested, prepared) > 0
    assert cycle * path * shared <= shared / 16
    return {"cycle": str(cycle), "path": str(path), "shared": str(shared), "product": str(cycle * path * shared)}


def reversed_preparation_check():
    first = {
        (0, 1): matrix(1, Gaussian(1, 1), Gaussian(-1, 1), 1),
        (2, 3): matrix(1, 0, 0, IMAGINARY),
        (4, 5): IDENTITY,
        (6, 7): IDENTITY,
    }
    second = {
        (1, 2): matrix(Gaussian(1, 1), 1, -1, Gaussian(1, -1)),
        (0, 3): matrix(2, Gaussian(0, -1), Gaussian(0, -1), 2),
        (4, 7): IDENTITY,
        (5, 6): IDENTITY,
    }
    seed = {0, 3, 4, 5}
    first_tests = {edge: label for edge, label in first.items() if seed.intersection(edge)}
    second_tests = {edge: label for edge, label in second.items() if seed.intersection(edge)}
    forward = density_trace(first_tests, second)
    reverse = density_trace(second_tests, first)
    assert forward == Fraction(49, 1440) and reverse == Fraction(1, 16)
    complete = density_trace(first, second)
    assert complete == density_trace(second, first) == forward
    return {
        "seed": sorted(seed),
        "second_preparation_passes_first_tests": str(forward),
        "first_preparation_passes_second_tests": str(reverse),
        "complete_overlap_squared_both_directions": str(complete),
    }


def sharp_bound_checks():
    # The blocks are disjoint. Each block probability is a direct density trace.
    pairs = {(0, 1): IDENTITY, (2, 3): IDENTITY}
    swapped = {(0, 3): IDENTITY, (1, 2): IDENTITY}
    rewired_pairs = density_trace(pairs, swapped)
    open_pair = density_trace({(0, 1): IDENTITY}, {(0, 2): IDENTITY, (1, 3): IDENTITY})
    rows = {}
    for mismatches in range(8):
        upper = rewired_pairs ** (mismatches // 2) * open_pair ** (mismatches % 2)
        lower = open_pair**mismatches
        assert upper == Fraction(1, 4 ** ((mismatches + 1) // 2))
        assert lower == Fraction(1, 4**mismatches)
        rows[str(mismatches)] = {"upper": str(upper), "canonical_lower": str(lower)}
    return rows


def local_unitary_check():
    source = {(0, 1): PALETTE[4], (2, 3): PALETTE[5], (4, 5): PALETTE[2]}
    target = {(0, 3): PALETTE[4], (1, 2): transpose(PALETTE[5]), (4, 5): PALETTE[2]}
    permutation = (0, 3, 2, 1, 4, 5)
    for bits in product(BITS, repeat=6):
        assert ket_numerator(source, tuple(bits[v] for v in permutation)) == ket_numerator(target, bits)
    assert prod(scale_squared(label) for label in source.values()) == prod(
        scale_squared(label) for label in target.values()
    )
    return {"permutation": list(permutation), "basis_coefficients": 64}


def summability_checks():
    def overlap(n):
        return Fraction(n * n - 1, n * n + 1)

    assert overlap(1) == 0
    for n in range(1, 257):
        rotation = matrix(n*n - 1, -2*n, 2*n, n*n - 1)
        scale = Gaussian((n*n + 1)**2)
        assert multiply(rotation, conjugate(transpose(rotation))) == matrix(scale, 0, 0, scale)
        assert density_trace({(0, 1): IDENTITY}, {(0, 1): rotation}) == overlap(n)**2
        infidelity = 1 - overlap(n)**2
        assert infidelity == Fraction(4 * n * n, (n * n + 1)**2)
        assert infidelity <= Fraction(4, n * n)
    tails = []
    for n in (1, 4, 16, 64):
        values = [overlap(j) for j in range(n + 1, 2 * n + 1)]
        squared_norm_gap = 2 * (1 - prod(values))
        assert squared_norm_gap <= 2 * sum(1 - a for a in values)
        assert 2 * sum(1 - a for a in values) <= 2 * sum(1 - a*a for a in values)
        assert 2 * sum(1 - a*a for a in values) <= Fraction(8, n)
        tails.append([n, 2 * n])
    for power in range(8):
        start = 2**power
        total = Fraction(0)
        for j in range(start, 2 * start):
            denominator = isqrt(j - 1) + 1
            infidelity = 1 - overlap(denominator)**2
            assert infidelity >= Fraction(1, 4 * j)
            total += infidelity
        assert total >= Fraction(1, 8)
    return {"first_factor_orthogonal": True, "summable_tail_intervals": tails, "divergent_dyadic_blocks": 8}


def main():
    for label in PALETTE:
        scale = Gaussian(scale_squared(label))
        assert multiply(label, conjugate(transpose(label))) == matrix(scale, 0, 0, scale)
    print(json.dumps({
        "arithmetic": "Gaussian integers and fractions.Fraction",
        "cycles": cycle_checks(),
        "shared_edge_cases": shared_checks(),
        "open_path_labels_per_length": len(PALETTE),
        "open_path_probabilities": open_path_checks(),
        "mixed_components": mixed_components_check(),
        "reversed_preparation": reversed_preparation_check(),
        "sharp_mismatch_bounds": sharp_bound_checks(),
        "finite_support_swap": local_unitary_check(),
        "summability_controls": summability_checks(),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
