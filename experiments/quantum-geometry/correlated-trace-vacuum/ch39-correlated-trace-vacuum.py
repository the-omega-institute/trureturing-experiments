"""Exact finite covariance checks for the trace-restricted vacuum bound."""

from fractions import Fraction as F
from itertools import product
from typing import NamedTuple


class Field(NamedTuple):
    coordinates: tuple
    phase: int  # The coordinates are multiplied by i to this power.


def dot(first, second):
    return sum(x * y for x, y in zip(first, second))


def gram(fields):
    return [[dot(first.coordinates, second.coordinates) for second in fields]
            for first in fields]


def determinant(matrix):
    rows = [row.copy() for row in matrix]
    result = F(1)
    for column, row in enumerate(rows):
        pivot = row[column]
        assert pivot > 0
        result *= pivot
        for below in rows[column + 1:]:
            factor = below[column] / pivot
            for index in range(column + 1, len(row)):
                below[index] -= factor * row[index]
    return result


def covariance_fields(widths, add_noise):
    count = len(widths)
    coordinates = []
    momenta = []
    # S = (I + projection onto the constant vector) diag(widths).
    # Its inverse transpose gives the reciprocal momentum coordinates.
    for index, width in enumerate(widths):
        position = tuple(width * (F(index == row) + F(1, count)) for row in range(count))
        momentum = tuple((F(index == row) - F(1, 2 * count)) / (2 * width)
                         for row in range(count))
        # A common independent Gaussian displacement adds rank-one position noise.
        coordinates.append(Field((*position, width if add_noise else F(0)), 0))
        momenta.append(Field((*momentum, F(0)), 1))
    return coordinates, momenta


def symmetric_tensor(terms):
    size = len(terms[0][1].coordinates)
    real = [[F(0) for _ in range(size)] for _ in range(size)]
    imaginary = [[F(0) for _ in range(size)] for _ in range(size)]
    for coefficient, first, second in terms:
        phase = (first.phase + second.phase) % 4
        matrix = real if phase % 2 == 0 else imaginary
        sign = 1 if phase < 2 else -1
        for i, j in product(range(size), repeat=2):
            entry = (first.coordinates[i] * second.coordinates[j]
                     + second.coordinates[i] * first.coordinates[j]) / 2
            matrix[i][j] += sign * coefficient * entry
    return real, imaginary


def tensor_squared(terms):
    return sum(entry**2 for matrix in symmetric_tensor(terms) for row in matrix for entry in row)


def wick_variance(terms):
    variance = F(0)
    for (coef, x, y), (other, u, v) in product(terms, repeat=2):
        # Take the real part after restoring the phases of the contractions.
        phase = (u.phase + v.phase - x.phase - y.phase) % 4
        contraction = (
            dot(x.coordinates, u.coordinates) * dot(y.coordinates, v.coordinates)
            + dot(x.coordinates, v.coordinates) * dot(y.coordinates, u.coordinates)
        )
        variance += coef * other * (1, 0, -1, 0)[phase] * contraction
    return variance


def check_dense_covariance():
    # Two real oscillators each at squared momenta 24, 48, and 80.
    mode_weights = (5, 5, 7, 7, 9, 9)
    widths = tuple(F(index + 2, 20 * bracket**4) for index, bracket in enumerate(mode_weights))
    count, radius = len(widths), 9
    coordinates, momenta = covariance_fields(widths, add_noise=True)
    noiseless, _ = covariance_fields(widths, add_noise=False)
    q_gram, p_gram = gram(coordinates), gram(momenta)
    pure_determinant = determinant(gram(noiseless)) * determinant(p_gram)
    mixed_determinant = determinant(q_gram) * determinant(p_gram)
    assert pure_determinant == F(1, 4)**count
    assert mixed_determinant / pure_determinant == F(5, 2)
    for i, j in product(range(count), repeat=2):
        assert q_gram[i][j] > 0
        assert p_gram[i][j] != 0  # Both Gram matrices have dense cross-mode entries.
        assert dot(coordinates[i].coordinates, momenta[j].coordinates) == F(i == j, 2)
    assert all(q_gram[i][i] * p_gram[i][i] > F(1, 4) for i in range(count))

    # At ell = m0 = 1 and h = 2 the actual coefficient is (|k|^2 - 12)/24.
    coefficients = tuple(F(bracket**2 - 13, 24) for bracket in mode_weights)
    momentum_terms = [(a, p, p) for a, p in zip(coefficients, momenta)]
    momentum_squared = tensor_squared(momentum_terms)
    gram_squared = sum(
        coefficients[i] * coefficients[j] * p_gram[i][j]**2
        for i, j in product(range(count), repeat=2)
    )
    weighted_momentum = [a * p_gram[i][i] for i, a in enumerate(coefficients)]
    trace = sum(weighted_momentum)
    assert momentum_squared == gram_squared
    assert momentum_squared > sum(value**2 for value in weighted_momentum)
    assert momentum_squared >= trace**2 / count

    assert all(radius**2 < 4 * (weight**2 - 1) <= 4 * radius**2 for weight in mode_weights)
    common_width_squared = q_gram[0][0] / widths[0]**2
    assert all(q_gram[i][i] == common_width_squared * width**2
               for i, width in enumerate(widths))
    delta_squared = common_width_squared * sum(
        bracket**3 * width for bracket, width in zip(mode_weights, widths)
    )**2
    coordinate_weight = sum(bracket**6 * q_gram[i][i] for i, bracket in enumerate(mode_weights))
    annular_scale = F(radius**8, 51200)
    for i, bracket in enumerate(mode_weights):
        weight_squared = bracket**6 * q_gram[i][i]
        assert weighted_momentum[i] >= annular_scale / weight_squared
    assert trace >= annular_scale * count**3 / delta_squared
    assert momentum_squared >= annular_scale**2 * count**5 / delta_squared**2

    mixed_block = ((F(1, 3), F(1, 4)), (-F(1, 4), F(1, 5)))
    position_block = ((F(1, 3), -F(1, 4)), (-F(1, 4), F(1, 5)))
    mixed_terms = []
    position_terms = []
    weighted_positions = F(0)
    for start in range(0, count, 2):
        derivative_weight = mode_weights[start]**6
        a = coefficients[start]
        for i, j in product(range(2), repeat=2):
            mixed_terms.append((derivative_weight * mixed_block[i][j],
                                coordinates[start + i], momenta[start + j]))
            position_terms.append((derivative_weight * position_block[i][j],
                                   coordinates[start + i], coordinates[start + j]))
        weighted_positions += derivative_weight**2 / a * sum(
            mixed_block[i][j] * mixed_block[l][j] * q_gram[start + i][start + l]
            for i, j, l in product(range(2), repeat=3)
        )
    assert weighted_positions <= 50 * (1 + radius**2)**2 * coordinate_weight
    assert tensor_squared(mixed_terms) <= trace * weighted_positions
    assert tensor_squared(position_terms) <= coordinate_weight**2
    terms = momentum_terms + mixed_terms + position_terms
    variance = wick_variance(terms)
    assert variance == 2 * tensor_squared(terms)
    assert variance > momentum_squared
    print(f"dense six-oscillator covariance determinant ratio={mixed_determinant / pure_determinant}")
    print("momentum Gram, annular bounds, lower-order terms, and Wick norm verified exactly")


def check_squeezed_cancellation():
    cosh, sinh = F(5, 4), F(3, 4)
    assert cosh**2 - sinh**2 == 1
    # Multiply all columns by sqrt(2) and restore the common factor in tensors.
    trace_q, trace_p = Field((cosh, sinh), 0), Field((cosh, -sinh), 1)
    other_q, other_p = Field((sinh, cosh), 0), Field((-sinh, cosh), 1)
    assert dot(trace_q.coordinates, trace_p.coordinates) / 2 == F(1, 2)
    assert dot(other_q.coordinates, other_p.coordinates) / 2 == F(1, 2)
    assert dot(trace_q.coordinates, other_p.coordinates) == 0
    assert dot(other_q.coordinates, trace_p.coordinates) == 0
    assert cosh * (-sinh) - sinh * cosh != 0
    trace = [(F(1, 2), trace_q, trace_q), (F(1, 2), trace_p, trace_p)]
    complement = [(F(1, 2), other_q, other_q), (F(1, 2), other_p, other_p)]
    assert symmetric_tensor(trace) == symmetric_tensor(complement)
    assert wick_variance(trace) == F(225, 64)
    difference = trace + [(-coef, first, second) for coef, first, second in complement]
    assert tensor_squared(difference) == wick_variance(difference) == 0
    print(f"two-mode squeeze gives trace variance {wick_variance(trace)} and joint difference zero")


if __name__ == "__main__":
    check_dense_covariance()
    check_squeezed_cancellation()
