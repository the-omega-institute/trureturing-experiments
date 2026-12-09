"""Check ordered-interval moment recovery and the reflective collision exactly."""

from fractions import Fraction as Q
from math import prod


prime = 1_000_000_007
size = 64


def residue(value):
    return value.numerator * pow(value.denominator, -1, prime) % prime


def row_eliminate(matrix, target=None):
    width = len(matrix)
    augmented = [list(row) + ([] if target is None else [target[k]])
                 for k, row in enumerate(matrix)]
    determinant = 1
    for column in range(width):
        pivot = next(i for i in range(column, width) if augmented[i][column])
        if pivot != column:
            augmented[pivot], augmented[column] = augmented[column], augmented[pivot]
            determinant *= -1
        current = augmented[column][column]
        determinant = determinant * current % prime
        inverse = pow(current, -1, prime)
        augmented[column] = [value * inverse % prime for value in augmented[column]]
        for row, values in enumerate(augmented):
            if row != column and values[column]:
                factor = values[column]
                augmented[row] = [(value - factor * entry) % prime
                                  for value, entry in zip(values, augmented[column])]
    return determinant if target is None else [row[-1] for row in augmented]


def center(address):
    return Q(2 * address - 63, 64)


def moments(kernels, powers):
    return [[sum(residue(probability) * pow(residue(point), k, prime)
                 for probability, point in atoms) % prime
             for atoms in kernels] for k in powers]


def check_recovery():
    error = Q(3, 256)
    point_kernels = [((Q(1), center(s)),) for s in range(size)]
    kernels = point_kernels.copy()
    for address in (20, 43):
        kernels[address] = ((Q(1, 3), center(address) - error),
                            (Q(2, 3), center(address) + error))
    matrix = moments(kernels, range(size))
    integrated_determinant = 0
    for w, x in kernels[20]:
        for v, y in kernels[43]:
            sample = [center(s) for s in range(size)]
            sample[20], sample[43] = x, y
            factor = prod(residue(sample[t] - sample[s])
                          for s in range(size) for t in range(s + 1, size)) % prime
            integrated_determinant = (integrated_determinant + residue(w * v) * factor) % prime
    assert row_eliminate(matrix) == integrated_determinant
    unknown = [s-32 for s in range(size)]
    observed = [sum(a*b for a, b in zip(row, unknown)) % prime for row in matrix]
    assert row_eliminate(matrix, observed) == [value % prime for value in unknown]

    # Mixed positive kernels suffice for the odd subsystem. Reflecting
    # them to the negative half gives one symmetric static detector.
    positive = [((Q(1, 4), center(s) - error), (Q(3, 4), center(s) + error))
                for s in range(32, 64)]
    odd_matrix = moments(positive, range(1, 64, 2))
    odd_mass = [(1 if j % 2 == 0 else -1) * (j+1) for j in range(32)]
    odd_observed = [sum(a*b for a, b in zip(row, odd_mass)) % prime for row in odd_matrix]
    assert row_eliminate(odd_matrix, odd_observed) == [value % prime for value in odd_mass]
    print("PASS. Independent-column determinant identity and exact modular inversion for 64 ordinary and 32 odd moments.")


def check_boundary():
    for radius in (Q(0), Q(1, 2), Q(15, 16), Q(1)):
        errors = radius / 64
        outputs = tuple(center(s) + errors if s % 2 == 0 else center(s) - errors
                        for s in range(size))
        assert all(x == -y for x, y in zip(outputs, reversed(outputs)))
        assert all(outputs[s+1] - outputs[s] == (1-radius) / 32
                   for s in range(0, size, 2))
        assert sum((-1)**s * x for s, x in enumerate(outputs)) == -(1-radius)
        if radius == 1:
            signal = tuple(sum((-1)**s * x**k for s, x in enumerate(outputs))
                           for k in range(size))
            assert signal == (0,) * size and len(set(outputs)) == 32
    print("PASS. One reflection-equivariant static detector erases the first bit when adjacent intervals touch.")


def check_wider_kernels():
    for bit in range(6):
        width = 2**bit
        groups = [
            tuple(range(start, start + width))
            for start in range(0, size, width)
        ]
        assert all(center(group[-1]) - center(group[0]) == Q(width - 1, 32)
                   for group in groups)
        columns = [
            tuple(sum(1 - 2 * (address >> column & 1) for address in group)
                  for group in groups)
            for column in range(6)
        ]
        assert all(not any(column) for column in columns[:bit])
        for first in range(bit, 6):
            for second in range(bit, 6):
                assert sum(x*y for x, y in zip(columns[first], columns[second])) == (
                    size * width if first == second else 0
                )

        paired = [(s, s ^ width) for s in range(size) if s & width == 0]
        midpoints = [(center(a) + center(b)) / 2 for a, b in paired]
        assert len(set(midpoints)) == 32
        assert all(abs(center(a) - midpoint) == Q(width, 64)
                   for (a, _), midpoint in zip(paired, midpoints))
        assert all((a >> bit & 1) != (b >> bit & 1) for a, b in paired)
    print("PASS. Aligned blocks and bit exchanges have the stated sharp ranks and errors.")


def check_bit_scores():
    slope = Q(2)
    for radius in (Q(1, 2), Q(3, 4), Q(15, 16), Q(63, 64)):
        gap = 2 * (1 - radius)
        q = min(Q(1), slope * gap)
        assert q / gap <= slope
        rare = [q if s % 2 == 0 else 0 for s in range(size)]
        attenuated = [Q(1, 2) + (-1)**s * q / 4 for s in range(size)]
        bias_factor_rare = sum((-1)**s * value for s, value in enumerate(rare)) / size
        bias_factor_attenuated = sum((-1)**s * value for s, value
                                     in enumerate(attenuated)) / size
        rare_baseline = sum(rare) / size
        attenuated_baseline = sum(attenuated) / size
        assert rare_baseline == bias_factor_rare == q / 2
        assert attenuated_baseline == Q(1, 2) and bias_factor_attenuated == q / 4
        assert bias_factor_rare**2 / (rare_baseline * (1-rare_baseline)) == q / (2-q)
        assert bias_factor_attenuated**2 / (attenuated_baseline * (1-attenuated_baseline)) == q*q/4
    print("PASS. The two Bernoulli score models have linear and quadratic information factors.")


if __name__ == "__main__":
    check_recovery()
    check_boundary()
    check_wider_kernels()
    check_bit_scores()
