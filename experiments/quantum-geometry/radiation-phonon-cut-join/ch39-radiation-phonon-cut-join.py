"""Replay the radiation cubic vertex and the single-ray cut-and-join spectrum.

Run with Python 3 and NumPy. The power-sum characteristic polynomials and
the integer resonance geometry are checked with exact arithmetic.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import factorial, gcd, prod, sqrt

import numpy as np


SOUND_SPEED = 1 / sqrt(3)


def primitive_ray(vector):
    divisor = gcd(*vector)
    return tuple(component // divisor for component in vector), divisor


def check_resonance_geometry():
    vectors = [vector for vector in product(range(-2, 3), repeat=3) if any(vector)]
    for first, second in product(vectors, repeat=2):
        scalar_product = sum(a * b for a, b in zip(first, second))
        first_square = sum(a**2 for a in first)
        second_square = sum(b**2 for b in second)
        resonant = scalar_product > 0 and scalar_product**2 == first_square * second_square
        ray, first_multiple = primitive_ray(first)
        other_ray, second_multiple = primitive_ray(second)
        assert resonant == (ray == other_ray)
        if resonant:
            summed = tuple(a + b for a, b in zip(first, second))
            assert primitive_ray(summed) == (ray, first_multiple + second_multiple)
    print(f"integer criterion checked on {len(vectors)**2} ordered momentum pairs")


def field_factors(leg, volume):
    direction, momentum = leg
    momentum = np.array(momentum)
    frequency = SOUND_SPEED * np.linalg.norm(momentum)
    field = 1 / sqrt(2 * frequency * volume)
    return -1j * direction * frequency * field, 1j * direction * momentum * field


def check_vertex():
    volume = 7
    coupling = 0.4
    for ray, multiples in product(((1, 0, 0), (2, -1, 1), (0, -1, 0)), ((1, 1), (1, 3), (2, 5))):
        n, m = multiples
        p = tuple(n * component for component in ray)
        q = tuple(m * component for component in ray)
        k = tuple((n + m) * component for component in ray)
        legs = ((-1, k), (1, p), (1, q))
        assignments = sorted(set(permutations(legs)))
        multiplicity = 1 if p == q else 2
        assert len(assignments) == 3 * multiplicity
        momentum_gradient, momentum_cube = 0j, 0j
        for assignment in assignments:
            signed_sum = sum(direction * np.array(vector) for direction, vector in assignment)
            assert np.all(signed_sum == 0)
            first, second, third = [field_factors(leg, volume) for leg in assignment]
            # The torus integral of each momentum-conserving exponential is V.
            momentum_gradient += volume * first[0] * np.dot(second[1], third[1])
            momentum_cube -= volume * first[0] * second[0] * third[0]

        fundamental = SOUND_SPEED * np.linalg.norm(ray)
        scale = coupling * fundamental**1.5 * sqrt(n * m * (n + m)) / sqrt(2 * volume)
        np.testing.assert_allclose(coupling * momentum_gradient, -4.5j * multiplicity * scale, rtol=2e-14)
        np.testing.assert_allclose(coupling * momentum_cube, 1.5j * multiplicity * scale, rtol=2e-14)
        np.testing.assert_allclose(
            coupling * (momentum_gradient + momentum_cube) / multiplicity, -3j * scale, rtol=2e-14
        )
    print("nine radiation vertices agree, including p=q and the doubled p≠q coefficient")


def partitions(total, maximum):
    if total == 0:
        yield ()
    for size in range(min(maximum, total), 0, -1):
        for rest in partitions(total - size, size):
            yield (size,) + rest


def partition_basis(total):
    shapes = list(partitions(total, total))
    occupations = []
    for shape in shapes:
        counts = Counter(shape)
        occupations.append(tuple(counts[mode] for mode in range(1, total + 1)))
    return shapes, occupations


def occupation_matrix(occupations):
    indices = {state: index for index, state in enumerate(occupations)}
    matrix = np.zeros((len(indices), len(indices)))
    for column, state in enumerate(occupations):
        occupied = [mode for mode, count in enumerate(state, start=1) if count]
        for n, m in product(occupied, repeat=2):
            joined = list(state)
            first_count = joined[n - 1]
            joined[n - 1] -= 1
            second_count = joined[m - 1]
            if second_count == 0:
                continue
            joined[m - 1] -= 1
            joined[n + m - 1] += 1
            weight = sqrt(n * m * (n + m) * first_count * second_count * joined[n + m - 1]) / 2
            row = indices[tuple(joined)]
            matrix[row, column] += weight
            matrix[column, row] += weight
    return matrix


def power_sum_terms(state):
    # Apply the two differential operators in the monomial power-sum basis.
    total = len(state)
    for joined in range(2, total + 1):
        for n in range(1, joined // 2 + 1):
            m = joined - n
            multiplicity = 1 if n == m else 2
            derivative = state[n - 1] * (state[m - 1] - (n == m))
            if derivative:
                target = list(state)
                target[n - 1] -= 1
                target[m - 1] -= 1
                target[joined - 1] += 1
                yield tuple(target), multiplicity * n * m * derivative // 2
            if state[joined - 1]:
                target = list(state)
                target[joined - 1] -= 1
                target[n - 1] += 1
                target[m - 1] += 1
                yield tuple(target), multiplicity * joined * state[joined - 1] // 2


def z_factor(occupation):
    return prod(mode**count * factorial(count) for mode, count in enumerate(occupation, start=1))


def content(shape):
    return sum(size * (size - 2 * row + 1) // 2 for row, size in enumerate(shape, start=1))


def check_exact_characteristic(matrix, roots):
    # Newton identities: traces determine the monic characteristic polynomial.
    size = len(roots)
    current = np.eye(size, dtype=object)
    traces = [0]
    for _ in roots:
        current = matrix @ current
        traces.append(sum(current[index, index] for index in range(size)))
    coefficients = [1]
    for order in range(1, size + 1):
        numerator = sum(coefficients[order - k] * traces[k] for k in range(1, order + 1))
        assert numerator % order == 0
        coefficients.append(-numerator // order)

    expected = [1]
    for root in roots:
        updated = [0] * (len(expected) + 1)
        for index, coefficient in enumerate(expected):
            updated[index] += coefficient
            updated[index + 1] -= root * coefficient
        expected = updated
    assert coefficients == expected


def check_spectra():
    for total in range(2, 10):
        shapes, occupations = partition_basis(total)
        values = sorted(map(content, shapes))
        assert (values[0], values[-1]) == (-total * (total - 1) // 2, total * (total - 1) // 2)
        matrix = occupation_matrix(occupations)
        numerical = np.linalg.eigvalsh(matrix)
        np.testing.assert_allclose(numerical, values, rtol=0, atol=5e-13)

        indices = {state: index for index, state in enumerate(occupations)}
        powers = np.zeros(matrix.shape, dtype=object)
        for column, state in enumerate(occupations):
            for target, weight in power_sum_terms(state):
                powers[indices[target], column] += weight
        check_exact_characteristic(powers, values)
        normalizers = np.sqrt([z_factor(state) for state in occupations])
        balanced = powers.astype(float) * normalizers[:, None] / normalizers[None, :]
        np.testing.assert_allclose(matrix, balanced, rtol=2e-15, atol=1e-14)

        lengths = np.array([len(shape) for shape in shapes])
        phases = (1j)**lengths
        cubic = phases[:, None] * matrix * phases.conj()[None, :]
        expected_phase = 1j * (lengths[:, None] - lengths[None, :])
        np.testing.assert_allclose(cubic, expected_phase * matrix, rtol=0, atol=0)
        print(f"N={total}, dimension={len(shapes)}, exact full spectrum, norm={values[-1]}")


def check_large_extremal_states():
    for total in (12, 16, 24):
        _, occupations = partition_basis(total)
        row = {state: Fraction(1, z_factor(state)) for state in occupations}
        column = {state: (-1)**(total - sum(state)) * coefficient for state, coefficient in row.items()}
        row_image, column_image = defaultdict(Fraction), defaultdict(Fraction)
        for state, row_coefficient in row.items():
            for target, weight in power_sum_terms(state):
                row_image[target] += weight * row_coefficient
                column_image[target] += weight * column[state]

        extremum = total * (total - 1) // 2
        assert all(row_image[state] == extremum * row[state] for state in row)
        assert all(column_image[state] == -extremum * column[state] for state in column)
        relative = Fraction(extremum, total)
        assert relative == Fraction(total - 1, 2)
        print(f"N={total}, exact row and column eigenstates, |eigenvalue|/N={relative}")


if __name__ == "__main__":
    check_resonance_geometry()
    check_vertex()
    check_spectra()
    check_large_extremal_states()
