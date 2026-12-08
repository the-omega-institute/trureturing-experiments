"""Replay the two-letter signed half-turns and the clean two-pulse circuit."""

from fractions import Fraction
from itertools import product


BASIS = tuple(tuple(int(row == col) for row in range(4)) for col in range(4))


def quaternion_product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(quaternion):
    a, b, c, d = quaternion
    return a, -b, -c, -d


def bilateral_columns(left, right):
    return tuple(
        quaternion_product(quaternion_product(left, vector), conjugate(right))
        for vector in BASIS
    )


def gaussian_product(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c


def reflect_scalar(quaternion):
    return tuple(-value for value in conjugate(quaternion))


def replay():
    half_units = {
        (Fraction(1, 2), *(Fraction(sign, 2) for sign in signs))
        for signs in product((-1, 1), repeat=3)
    }
    literal_actions = {bilateral_columns(a, b) for a, b in product(half_units, repeat=2)}
    assert len(literal_actions) == 64

    pairs_by_axis = {}
    for axis in (1, 2, 3):
        source = tuple(Fraction(-1 if index == axis else 1, 2) for index in range(4))
        target = quaternion_product(BASIS[axis], source)
        assert source in half_units and target in half_units and conjugate(source) in half_units
        relative = quaternion_product(target, conjugate(source))
        assert relative == BASIS[axis]
        action = bilateral_columns(relative, relative)
        assert action not in literal_actions
        negative_pair = frozenset({1, 2, 3} - {axis})
        expected = tuple(
            tuple(-value if index in negative_pair else value for value in vector)
            for index, vector in enumerate(BASIS)
        )
        assert action == expected
        for control, vector in product((0, 1), BASIS):
            selected = relative if control else BASIS[0]
            reflected = reflect_scalar(vector)
            reflected = reflect_scalar(quaternion_product(selected, reflected))
            assert quaternion_product(selected, reflected) == quaternion_product(
                quaternion_product(selected, vector), conjugate(selected)
            )
        pairs_by_axis[axis] = negative_pair

    cases = 0
    for active, step in product((1, 2, 3), range(-25, 26)):
        j, k = sorted({1, 2, 3} - {active})
        first = pairs_by_axis[k]
        middle = pairs_by_axis[active]
        final = pairs_by_axis[j]
        assert first ^ middle == final
        parameter = Fraction(step, 17)
        phase_real = (1 - parameter**2) / (1 + parameter**2)
        phase_imag = 2 * parameter / (1 + parameter**2)
        full_real, full_imag = gaussian_product((phase_real, phase_imag), (phase_real, phase_imag))
        for coordinate, initial in product(range(4), (0, 1)):
            qubit = initial ^ (coordinate in first)
            first_phase = (phase_real, phase_imag if qubit == 0 else -phase_imag)
            qubit ^= coordinate in middle
            second_phase = (phase_real, phase_imag if qubit == 0 else -phase_imag)
            qubit ^= coordinate in final
            assert qubit == initial
            expected_phases = {
                0: (full_real, full_imag if initial == 0 else -full_imag),
                active: (full_real, -full_imag if initial == 0 else full_imag),
            }
            assert gaussian_product(first_phase, second_phase) == expected_phases.get(coordinate, (1, 0))
            cases += 1
    print(f"Verified 64 literals, 3 shortest half-turn words, scalar-reflection control, and {cases} circuit cases.")


if __name__ == "__main__":
    replay()
