"""Exact pressure-square and complex momentum Gram checks."""

from fractions import Fraction as F
from itertools import product
from typing import NamedTuple


class Field(NamedTuple):
    real: tuple
    imaginary: tuple


def dot(first, second):
    return sum(x * y for x, y in zip(first, second))


def inner(first, second):
    return (
        dot(first.real, second.real) + dot(first.imaginary, second.imaginary),
        dot(first.real, second.imaginary) - dot(first.imaginary, second.real),
    )


def combine(*terms):
    return Field(*(
        tuple(sum(weight * coordinate for (weight, _), coordinate in zip(terms, column))
              for column in zip(*(field[part] for _, field in terms)))
        for part in range(2)
    ))


def derivative(pair, wave_number):
    sine, cosine = pair
    return combine((-wave_number, cosine)), combine((wave_number, sine))


def symmetric_tensor(terms):
    size = len(terms[0][1].real)
    real = [[F(0) for _ in range(size)] for _ in range(size)]
    imaginary = [[F(0) for _ in range(size)] for _ in range(size)]
    for coefficient, first, second in terms:
        for i, j in product(range(size), repeat=2):
            entry_real = first.real[i] * second.real[j] - first.imaginary[i] * second.imaginary[j]
            entry_imaginary = first.real[i] * second.imaginary[j] + first.imaginary[i] * second.real[j]
            for matrix, entry in ((real, entry_real), (imaginary, entry_imaginary)):
                matrix[i][j] += coefficient * entry / 2
                matrix[j][i] += coefficient * entry / 2
    return real, imaginary


def squared_norm(tensor):
    return sum(entry**2 for matrix in tensor for row in matrix for entry in row)


def joint_fields(wave_numbers):
    count = 2 * len(wave_numbers)
    size = 2 * count + 1
    zero = (F(0),) * size
    trace, complement = [], []
    for slot, wave_number in enumerate(number for number in wave_numbers for _ in range(2)):
        width = F(1, 16 * wave_number**3)
        q, p, z, v = ([F(0)] * size for _ in range(4))
        # Shear the coordinate by Z and compensate in the complementary momentum.
        # The final coordinate represents a shared real Gaussian displacement.
        q[slot], q[count + slot], q[-1] = width, width / 3, width / 7
        p[slot] = 1 / (2 * width)
        z[count + slot], z[-1] = F(1), F(1, 5)
        v[slot], v[count + slot] = -F(1, 6), F(1, 2)
        trace.append((Field(tuple(q), zero), Field(zero, tuple(p))))
        complement.append((Field(tuple(z), zero), Field(zero, tuple(v))))
    verify_ccr(trace + complement)
    assert inner(trace[0][0], complement[2][0])[0] > 0
    assert inner(trace[0][1], complement[0][1])[0] < 0
    return trace, complement


def verify_ccr(pairs):
    for i, (q, p) in enumerate(pairs):
        for j, (other_q, other_p) in enumerate(pairs):
            assert inner(q, other_p)[1] == F(i == j, 2)
            assert inner(q, other_q)[1] == inner(p, other_p)[1] == 0


def check_pressure_square():
    expansion, mass, radiation = F(2), F(1), F(1, 3)
    density_derivative = (1 + radiation) * mass
    kappa = -2 * expansion / density_derivative
    pressure = 1 / (4 * expansion * (1 + radiation) * mass)
    positive_momentum = radiation * density_derivative * kappa**2 / (4 * expansion)
    old_momentum = expansion / (2 * mass)
    volume_mixed = -3 * radiation * density_derivative * kappa / (4 * expansion)
    trace_coefficient = (1 + radiation) * mass / (2 * expansion)
    assert (pressure, positive_momentum, old_momentum, volume_mixed) == (
        F(3, 32), F(1, 2), F(1), F(1, 2),
    )
    assert pressure - old_momentum * F(9, 4 * 24) == 0

    wave_numbers = (8, 13)
    trace, complement = joint_fields(wave_numbers)
    original, leading, remainder = [], [], []
    old_pairs, old_complement = [], []
    predicted_imaginary_squared = F(0)
    for block, wave_number in enumerate(wave_numbers):
        start = 2 * block
        q_pair, p_pair = zip(*trace[start:start + 2])
        z_pair, v_pair = zip(*complement[start:start + 2])
        old_q_weight = F(wave_number**2, 5)
        old_z_weight = F(1, 7)
        old_trace = [
            combine((1, p), (-old_q_weight, q), (-old_z_weight, z))
            for q, p, z in zip(q_pair, p_pair, z_pair)
        ]
        old_pairs.extend(zip(q_pair, old_trace))
        old_complement.extend(
            (z, combine((1, v), (-old_z_weight, q)))
            for q, z, v in zip(q_pair, z_pair, v_pair)
        )
        spatial_momentum = derivative([
            combine((-F(2, 3), p), (-trace_coefficient, q), (1, z))
            for q, p, z in zip(q_pair, p_pair, z_pair)
        ], wave_number)
        momentum_inverse = derivative(spatial_momentum, F(3, 2 * wave_number))
        # The inverse of -(2/3) k J is (3/(2k)) J.
        q_shift = -F(3, 2) * trace_coefficient - old_q_weight
        z_shift = F(3, 2) - old_z_weight
        assert spatial_momentum == derivative([
            combine((-F(2, 3), old), (F(2, 3) * q_shift, q), (F(2, 3) * z_shift, z))
            for old, q, z in zip(old_trace, q_pair, z_pair)
        ], wave_number)

        assert inner(p_pair[1], spatial_momentum[0])[1] == -trace_coefficient * wave_number / 2
        assert inner(p_pair[0], spatial_momentum[1])[1] == trace_coefficient * wave_number / 2
        assert inner(q_pair[1], spatial_momentum[0])[1] == F(wave_number, 3)
        assert inner(spatial_momentum[0], spatial_momentum[1])[1] == 0

        absorbed = pressure - old_momentum * F(9, 4 * wave_number**2)
        assert pressure / 2 < absorbed < pressure
        assert (positive_momentum - old_momentum + pressure * F(4 * wave_number**2, 9)
                == F(wave_number**2 - 12, 24))
        predicted_imaginary_squared += (
            4 * positive_momentum * absorbed * (trace_coefficient * wave_number / 2)**2
        )
        for q, p, z, c, inverse, old in zip(
            q_pair, p_pair, z_pair, spatial_momentum, momentum_inverse, old_trace
        ):
            shift = combine((q_shift, q), (z_shift, z))
            assert combine((1, inverse), (1, shift)) == old
            original.extend([
                (pressure, c, c), (positive_momentum, p, p),
                (-old_momentum, old, old), (volume_mixed, p, q),
            ])
            leading.extend([(absorbed, c, c), (positive_momentum, p, p)])
            remainder.extend([
                (-2 * old_momentum, inverse, shift), (-old_momentum, shift, shift),
                (volume_mixed, p, q),
            ])
        print(f"k={wave_number}, positive longitudinal coefficient={absorbed}")

    verify_ccr(old_pairs + old_complement)
    assert symmetric_tensor(original) == symmetric_tensor(leading + remainder)
    leading_squared = squared_norm(symmetric_tensor(leading))
    real_gram_squared = F(0)
    imaginary_gram_squared = F(0)
    gram_trace = sum(weight * inner(field, field)[0] for weight, field, _ in leading)
    for (weight, first, _), (other_weight, second, _) in product(leading, repeat=2):
        real, imaginary = inner(first, second)
        # Each coefficient is the square of its column's Gram weight.
        real_gram_squared += weight * other_weight * real**2
        imaginary_gram_squared += weight * other_weight * imaginary**2
    assert imaginary_gram_squared == predicted_imaginary_squared > 0
    assert leading_squared == real_gram_squared - imaginary_gram_squared
    assert leading_squared >= gram_trace**2 / len(leading) - imaginary_gram_squared
    full_squared = squared_norm(symmetric_tensor(original))
    remainder_squared = squared_norm(symmetric_tensor(remainder))
    assert 0 < remainder_squared < leading_squared / 16
    assert full_squared >= F(9, 16) * leading_squared
    print(f"complex Gram subtraction={imaginary_gram_squared}, exact tensor norm verified")
    print(f"remainder squared norm / leading squared norm={float(remainder_squared / leading_squared):.8g}")
    relative_change = (full_squared - leading_squared) / leading_squared
    print(f"relative change of centered variance={float(relative_change):.8g}")


if __name__ == "__main__":
    check_pressure_square()
