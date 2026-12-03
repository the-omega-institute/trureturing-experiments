"""Exact finite checks for the continuum charged weak root calculation."""

from fractions import Fraction
import json


def oscillator_polynomial(coefficients):
    # Conjugate -d²/dY²+Y² by exp(-Y²/2).
    second_derivative = tuple(
        (degree + 2) * (degree + 1) * coefficient
        for degree, coefficient in enumerate(coefficients[2:])
    ) + (0,) * min(2, len(coefficients))
    return tuple(
        (2 * degree + 1) * coefficient - second_derivative[degree]
        for degree, coefficient in enumerate(coefficients)
    )


def hermite_polynomial(degree):
    # Apply the conjugated raising operator 2Y-d/dY.
    coefficients = [1]
    for _ in range(degree):
        raised = [0] * (len(coefficients) + 1)
        for exponent, coefficient in enumerate(coefficients):
            raised[exponent + 1] += 2 * coefficient
            if exponent:
                raised[exponent - 1] -= exponent * coefficient
        coefficients = raised
    return tuple(coefficients)


def line_checks():
    # Each tuple contains the exponents of (A, R, B).
    weak = ((1, 1, 0), (2, -1, 0))
    quark = ((0, 1, 1), (1, -1, 1))
    lepton = ((-2, 1, 1), (-1, -1, 1))
    roots = [tuple(a - b for a, b in zip(*pair)) for pair in (weak, quark, lepton)]
    assert roots == [(-1, 2, 0)] * 3
    assert weak[1][0] + 2 * weak[1][1] == 0
    a_power = roots[0][0] + 2 * roots[0][1]
    assert a_power == 3

    # A weight is q c_1(B)+k c_1(A); read its Pfaffian in order 12,13,14,23,24,34.
    weights = [(1, 2), (1, -1), (1, 0), (1, -3), (-1, -2), (-1, 1), (-1, 3)]
    periods = [(q, k, 0, 0, 0, 3 * q) for q, k in weights]
    indices = [a * f - b * e + c * d for a, b, c, d, e, f in periods]
    assert indices == [3] * 7
    assert [q * 3 * q for q, _ in weights] == indices  # Also with trivial A and R.
    root_periods = tuple(a - b for a, b in zip(periods[0], periods[1]))
    assert root_periods == (0, 3, 0, 0, 0, 0)
    return roots[0], a_power, root_periods, indices


def oscillator_checks(degree, levels):
    # Check unfolding in all residues, on both sides of m=0.
    x = Fraction(5, 7)
    alpha3 = Fraction(2, 5)
    for fourier in range(-24, 25):
        winding, residue = divmod(fourier, degree)
        previous_winding, previous_residue = divmod(fourier - degree, degree)
        assert previous_residue == residue
        assert x + 1 - winding == x - previous_winding
        assert fourier - degree * x - alpha3 == residue - degree * (x - winding) - alpha3
    for level in levels:
        polynomial = hermite_polynomial(level)
        assert oscillator_polynomial(polynomial) == tuple(
            (2 * level + 1) * coefficient for coefficient in polynomial
        )
        # On exp(-Y²/2) times a polynomial, d/dY+Y differentiates the polynomial.
        lowering = tuple(power * value for power, value in enumerate(polynomial) if power)
        expected = () if level == 0 else tuple(
            2 * level * value for value in hermite_polynomial(level - 1)
        )
        assert lowering == expected


def polarization_checks(levels):
    # One unit of iF/b from the derivative commutator and one from the curvature.
    gyro = sum((1, 1))
    shifts = []
    for phase in (1j, -1j):
        polarization = (1, phase)
        action = (gyro * 1j * phase, -gyro * 1j)
        shift = int(action[0].real)
        assert action == tuple(shift * component for component in polarization)
        shifts.append(shift)
    assert shifts == [-2, 2]

    # At fixed n, the target eigenvalue in units of b is 2*level+1, after removing q(n).
    # The integer offset in oscillator labels is half the magnetic shift.
    rows = []
    for level in (-1, *levels):
        internal = sum(level - shift // 2 >= 0 for shift in (0, 0, *shifts))
        gradients = int(level >= 0)  # D^dagger D is positive on these scalar levels.
        vectors, scalars = gradients, internal - gradients
        assert (vectors, scalars) == {-1: (0, 1), 0: (1, 2)}.get(level, (1, 3))
        assert 3 * vectors + scalars == 4 * gradients + internal - 2 * gradients
        rows.append([level, vectors, scalars])
    return gyro, shifts, rows


def main():
    root, a_power, periods, indices = line_checks()
    levels = list(range(8))
    oscillator_checks(a_power, levels)
    gyro, shifts, counts = polarization_checks(levels)

    trivial = tuple((a_power * angle) % 1 for angle in (Fraction(1, 3), Fraction(2, 3)))
    halfway = tuple((a_power * Fraction(1, 6)) % 1 for _ in range(2))
    assert trivial == (0, 0) and halfway == (Fraction(1, 2),) * 2
    # q_min/b = (2*pi/3)*sum_j dist(alpha_j,Z)^2/g_j.
    # For half turns the metric factor is >= 2 by the AM-GM inequality and st=1.
    # It is 2 on the square and 4/sqrt(3) on the selected shape.
    assert 4**2 > 2**2 * 3
    half_turn_q_over_b_pi_coefficient_lower_bound = Fraction(2, 3) * halfway[0] ** 2 * 2
    assert half_turn_q_over_b_pi_coefficient_lower_bound == Fraction(1, 3)
    # pi > 3 makes q_min/b strictly larger than one at this bound.
    assert 3 * half_turn_q_over_b_pi_coefficient_lower_bound == 1
    assert 1 + shifts[0] == -1
    return {
        "root_tensor_exponents_A_R_B": root,
        "matched_root_A_power": a_power,
        "chern_periods_12_13_14_23_24_34": periods,
        "seven_reference_indices": indices,
        "magnetic_field_in_units_of_pi": 2 * a_power,
        "magnetic_oscillator_multiplicity": a_power,
        "checked_oscillator_levels": levels,
        "gyromagnetic_factor": gyro,
        "circular_curvature_shifts_in_units_of_b": shifts,
        "level_external_vector_fields_internal_scalars_per_residue": counts,
        "trivial_null_turns_external_and_internal_ground_in_units_of_b": [1, 1 + shifts[0]],
        "half_null_turns_q_min_over_b_strict_lower_bound": 1,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable the exact checks.")
    print(json.dumps(main(), indent=2))
