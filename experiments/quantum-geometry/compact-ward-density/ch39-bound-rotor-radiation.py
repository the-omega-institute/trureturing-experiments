"""Exact continuity and far-zone source moments of two planar quantum rotors."""

from fractions import Fraction


def add_polynomials(*polynomials):
    result = {}
    for polynomial in polynomials:
        for mode, coefficient in polynomial.items():
            result[mode] = result.get(mode, 0) + coefficient
    return {mode: value for mode, value in result.items() if value}


def scale_polynomial(factor, polynomial):
    return add_polynomials({mode: factor * value for mode, value in polynomial.items()})


def multiply_polynomials(left, right):
    result = {}
    for left_mode, left_value in left.items():
        for right_mode, right_value in right.items():
            mode = left_mode + right_mode
            result[mode] = result.get(mode, 0) + left_value * right_value
    return add_polynomials(result)


def power(polynomial, exponent):
    result = {0: Fraction(1)}
    for _ in range(exponent):
        result = multiply_polynomials(result, polynomial)
    return result


def angular_modes(polynomial):
    """Represent the angular derivative divided by i in the Laurent basis."""
    return add_polynomials({mode: mode * value for mode, value in polynomial.items()})


def check_conservation():
    # Set the radius to one. Coordinates x and i*y have rational Laurent coefficients.
    half = Fraction(1, 2)
    position = ({-1: half, 1: half}, {-1: -half, 1: half})
    tangent = tuple(angular_modes(coordinate) for coordinate in position)

    def monomial(x_power, y_power):
        return multiply_polynomials(power(position[0], x_power), power(position[1], y_power))

    mass_checks = momentum_checks = omission_witnesses = 0
    for x_power in range(7):
        for y_power in range(7 - x_power):
            degree = x_power + y_power
            value = monomial(x_power, y_power)
            gradient = (
                scale_polynomial(x_power, monomial(x_power - 1, y_power)) if x_power else {},
                scale_polynomial(y_power, monomial(x_power, y_power - 1)) if y_power else {},
            )
            # The second endpoint sends each coordinate and tangent to its negative.
            mass_factor = 1 + (-1) ** degree
            current_factor = 1 + (-1) ** (degree + 1)
            dot_mass = angular_modes(scale_polynomial(mass_factor, value))
            current = add_polynomials(
                *(multiply_polynomials(tangent[j], gradient[j]) for j in range(2))
            )
            assert dot_mass == scale_polynomial(mass_factor, current)
            mass_checks += 1

            # Along the rod the gradient scales by (2s-1)^(degree-1).
            line_integral = Fraction(1, degree) if degree % 2 else Fraction(0)
            for tangent_i, position_i in zip(tangent, position):
                dot_current = angular_modes(
                    scale_polynomial(current_factor, multiply_polynomials(tangent_i, value))
                )
                kinetic_flux = add_polynomials(
                    *(
                        multiply_polynomials(multiply_polynomials(tangent_i, tangent[j]), gradient[j])
                        for j in range(2)
                    )
                )
                kinetic_flux = scale_polynomial(current_factor, kinetic_flux)
                bond_flux = add_polynomials(
                    *(
                        multiply_polynomials(multiply_polynomials(position_i, position[j]), gradient[j])
                        for j in range(2)
                    )
                )
                # Two angular derivatives contribute i^2, giving a plus sign in these coordinates.
                bond_flux = scale_polynomial(2 * line_integral, bond_flux)
                assert dot_current == add_polynomials(kinetic_flux, bond_flux)
                momentum_checks += 1
                if (x_power, y_power) == (1, 0):
                    assert dot_current != kinetic_flux
                    omission_witnesses += 1

    # For m=a=hbar=1, the inertia is 2 and the 0-to-2 angular frequency is 1.
    # A transition from ket |2> to bra <0| reads the Laurent coefficient at mode -2.
    inertia = Fraction(2)
    gap = Fraction(2) / inertia
    endpoint_xy = multiply_polynomials(position[0], position[1])
    tangent_xy = multiply_polynomials(tangent[0], tangent[1])
    quadrupole_over_i = -inertia * endpoint_xy[-2]
    kinetic_over_i = 2 * tangent_xy[-2] / inertia**2
    bond_over_i = 2 * endpoint_xy[-2] / inertia**2
    assert (quadrupole_over_i, kinetic_over_i, bond_over_i) == (
        Fraction(1, 2),
        Fraction(-1, 8),
        Fraction(-1, 8),
    )
    assert kinetic_over_i + bond_over_i == -gap**2 * quadrupole_over_i / 2
    print(
        f"Continuity: {mass_checks} mass and {momentum_checks} momentum checks. "
        f"Omitting the rod fails {omission_witnesses} components at f=x."
    )
    print(
        f"Cross transition divided by i: Q_xy={quadrupole_over_i}, "
        f"kinetic stress={kinetic_over_i}, rod stress={bond_over_i}."
    )


def normalized_filter_gain(harmonic):
    """Gain of three real samples at 0 and +/- pi/(3 Omega), normalized at Omega."""
    cosine = (1, Fraction(1, 2), Fraction(-1, 2), -1, Fraction(-1, 2), Fraction(1, 2))
    return Fraction(2, 3) * (1 + cosine[harmonic % 6])


def apply_readout(basis_state, gain, recoil_scale):
    """Apply the sum of real local tide operators to one full product basis state."""
    target, recoil = basis_state
    output = {}
    for shift in (-2, 2):
        target_harmonic = target + shift // 2
        recoil_harmonic = recoil + shift // 2
        output[target + shift, recoil] = target_harmonic**4 * gain(target_harmonic)
        output[target, recoil + shift] = recoil_scale * recoil_harmonic**4 * gain(recoil_harmonic)
    return output


def check_phase_scan(gain, recoil_scale, expected):
    u, v = (0, 2), (2, 0)
    left = apply_readout(u, gain, recoil_scale)
    right = apply_readout(v, gain, recoil_scale)
    assert all(not amplitudes.get(state, 0) for amplitudes in (left, right) for state in (u, v))
    output_states = left.keys() | right.keys()
    dephased = sum(
        (left.get(state, 0)**2 + right.get(state, 0)**2 for state in output_states),
        Fraction(0),
    ) / 2
    variances = []
    # Compute the squared norms in the full output space. The input normalization gives 1/2.
    for real, imaginary in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        squared_norm = Fraction(0)
        for state in output_states:
            left_value, right_value = left.get(state, 0), right.get(state, 0)
            squared_norm += (left_value + real * right_value)**2 + (imaginary * right_value)**2
        variances.append(squared_norm / 2)
    assert (dephased, tuple(variances)) == expected
    return dephased, tuple(variances)


def main():
    check_conservation()
    charge_sector = {
        (m, n) for m in range(-2, 3) for n in range(-2, 3) if m + n == 2 and m**2 + n**2 == 4
    }
    assert charge_sector == {(0, 2), (2, 0)}
    assert normalized_filter_gain(1) == normalized_filter_gain(-1) == 1
    assert normalized_filter_gain(3) == normalized_filter_gain(-3) == 0
    unfiltered = check_phase_scan(lambda _harmonic: 1, 1, (6564, (6566, 6562, 6564, 6564)))
    filtered = check_phase_scan(normalized_filter_gain, 1, (3, (5, 1, 3, 3)))
    reversed_gain = check_phase_scan(normalized_filter_gain, -1, (3, (1, 5, 3, 3)))
    missing_gain = check_phase_scan(normalized_filter_gain, 0, (Fraction(3, 2), (Fraction(3, 2),) * 4))
    print("All means vanish. Phases are (0, pi, pi/2, -pi/2).")
    for label, (baseline, scan) in (("Unfiltered", unfiltered), ("Filtered", filtered),
                                    ("Reversed recoil gain", reversed_gain)):
        values = ", ".join(str(value) for value in scan)
        print(f"{label} variance ({values}), dephased baseline {baseline}.")
    print(f"Zero recoil gain gives {missing_gain[0]} for every phase.")


if __name__ == "__main__":
    main()
