"""Exact finite replay of the reduced volume-clock controlled-Z witness."""

from fractions import Fraction
from math import isqrt


BASIS = range(4)
QUBIT = range(2)
NEGATIVE_QUARTER_TURNS = ((1, 0), (0, -1), (-1, 0), (0, 1))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def sqrt_bracket(value, scale):
    """Enclose sqrt(value) by rational endpoints with denominator scale."""
    numerator = isqrt(value.numerator * scale ** 2 // value.denominator)
    lower = Fraction(numerator, scale)
    upper = lower if lower ** 2 == value else Fraction(numerator + 1, scale)
    assert lower ** 2 <= value <= upper ** 2
    return lower, upper


def mixed_gap_bounds(baseline, gap_a, gap_b):
    energies = (baseline, baseline + gap_b, baseline + gap_a, baseline + gap_a + gap_b)
    ground, upper_b, upper_a, joint = (sqrt_bracket(energy, 10 ** 24) for energy in energies)
    # The positive quantity enclosed here is -D.
    return (
        upper_a[0] + upper_b[0] - ground[1] - joint[1],
        upper_a[1] + upper_b[1] - ground[0] - joint[0],
    )


def check_high_baseline():
    baseline, gap_a, gap_b = map(Fraction, (10000, 24, 24))
    lower, upper = mixed_gap_bounds(baseline, gap_a, gap_b)
    root = Fraction(isqrt(baseline.numerator))
    assert root ** 2 == baseline
    joint = baseline + gap_a + gap_b
    _, joint_root_upper = sqrt_bracket(joint, 10 ** 24)
    analytic_lower = gap_a * gap_b / (4 * joint * joint_root_upper)
    analytic_upper = gap_a * gap_b / (4 * baseline * root)
    assert 0 < analytic_lower <= lower <= upper <= analytic_upper
    # At tau_alpha=pi/2, the concurrence bound is pi times this coefficient.
    assert analytic_upper / 4 == Fraction(9, 250000)
    print("At baseline 10000 and gaps 24,24 the concurrence is bounded by 9*pi/250000 at tau_alpha=pi/2.")


def check_clock_gate():
    energy_a = energy_b = (Fraction(1, 2), Fraction(49, 2))
    joint_energies = tuple(left + right for left in energy_a for right in energy_b)
    assert joint_energies == (1, 25, 25, 49)
    roots = tuple(isqrt(energy.numerator) for energy in joint_energies)
    assert tuple(root ** 2 for root in roots) == joint_energies
    mixed_difference = roots[3] - roots[2] - roots[1] + roots[0]
    assert mixed_difference == -2

    sqrt_b = Fraction(2, 3)
    frequencies = tuple(Fraction(root) / sqrt_b for root in roots)
    momenta = tuple(-frequency for frequency in frequencies)
    assert all(momentum < 0 for momentum in momenta)
    assert all(-sqrt_b ** 2 * momentum ** 2 + energy == 0
               for momentum, energy in zip(momenta, joint_energies, strict=True))
    deparametrized_squared = (Fraction(1, 4),) * 4
    current_amplitude_squared = tuple(probability / (2 * frequency)
                                      for probability, frequency in zip(deparametrized_squared, frequencies, strict=True))
    assert sum(deparametrized_squared) == 1
    assert sum(2 * frequency * probability
               for frequency, probability in zip(frequencies, current_amplitude_squared, strict=True)) == 1

    phases = tuple(NEGATIVE_QUARTER_TURNS[root % 4] for root in roots)
    assert phases == ((0, -1), (0, -1), (0, -1), (0, 1))
    # Multiply the gate by i to remove the global phase, then apply it to |++>.
    real_gate = tuple((-imaginary, real) for real, imaginary in phases)
    assert real_gate == ((1, 0), (1, 0), (1, 0), (-1, 0))
    state = tuple(Fraction(sign, 2) for sign, _ in real_gate)
    assert dot(state, state) == 1
    matrix = (state[:2], state[2:])
    transpose = tuple(zip(*matrix, strict=True))
    for amplitudes in (matrix, transpose):
        reduced = tuple(tuple(dot(amplitudes[row], amplitudes[column]) for column in QUBIT) for row in QUBIT)
        assert reduced == ((Fraction(1, 2), 0), (0, Fraction(1, 2)))
    determinant = state[0] * state[3] - state[1] * state[2]
    assert 2 * abs(determinant) == 1

    def partial_transpose_entry(row, column):
        return state[(row & 2) | (column & 1)] * state[(column & 2) | (row & 1)]

    witness_vector = tuple(Fraction(value, 2) for value in (1, -1, -1, -1))
    assert dot(witness_vector, witness_vector) == 1
    expectation = sum(witness_vector[row] * partial_transpose_entry(row, column) * witness_vector[column]
                      for row in BASIS for column in BASIS)
    assert expectation == Fraction(-1, 2)

    # The average of the shared-time product outputs with phases +i and -i
    # has this real density matrix. It has two eigenvalues 1/2, one on |Phi>.
    real_part, imaginary_part = (1, 0, 0, -1), (0, 1, 1, 0)
    mixture = tuple(tuple(Fraction(real_part[row] * real_part[column] + imaginary_part[row] * imaginary_part[column], 4)
                          for column in BASIS) for row in BASIS)
    assert sum(mixture[i][i] for i in BASIS) == 1
    assert tuple(dot(row, state) for row in mixture) == tuple(amplitude / 2 for amplitude in state)
    mixture_squared = tuple(tuple(dot(row, column) for column in zip(*mixture, strict=True)) for row in mixture)
    assert mixture_squared == tuple(tuple(entry / 2 for entry in row) for row in mixture)
    print("Constraint and physical norms agree on the positive-frequency branch.")
    print("Controlled-Z up to global phase. Concurrence 1 and partial-transpose witness -1/2.")
    print("The optimal trace distance to shared-time product mixtures for this witness is 1/2.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_clock_gate()
    check_high_baseline()
