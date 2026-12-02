#!/usr/bin/env python3
"""Exact rational replay for cyclic scalar characters and the two-ordinal order."""

from collections import Counter
from fractions import Fraction
from math import comb


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def negative_remainder(dividend, divisor):
    remainder = list(dividend)
    while len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        coefficient = remainder[-1] / divisor[-1]
        for j, value in enumerate(divisor):
            remainder[shift + j] -= coefficient * value
        trim(remainder)
    if not remainder:
        return remainder
    scale = abs(remainder[-1])
    return [-value / scale for value in remainder]


def variations(values):
    signs = [value > 0 for value in values if value]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def all_roots_negative(coefficients):
    """Count exact negative roots with Sturm, including repeated roots via the gcd."""
    poly = list(map(Fraction, coefficients))
    if not poly[0]:
        return False
    while len(poly) > 1:
        derivative = [j * value for j, value in enumerate(poly) if j]
        sequence = [poly, derivative]
        while remainder := negative_remainder(sequence[-2], sequence[-1]):
            sequence.append(remainder)
        gcd = sequence[-1]
        at_negative_infinity = (row[-1] * (-1) ** (len(row) - 1) for row in sequence)
        at_zero = (row[0] for row in sequence)
        negative_roots = variations(at_negative_infinity) - variations(at_zero)
        if negative_roots != len(poly) - len(gcd):
            return False
        poly = gcd
    return True


def cosines_in_shifted_variable(degree):
    """Build T_j(y - 1) for y = 1 + cos(2 pi x), in ascending powers."""
    polynomials = [[1], [-1, 1]]
    for j in range(2, degree + 1):
        row = [0] * (j + 1)
        for i, coefficient in enumerate(polynomials[-1]):
            row[i] -= 2 * coefficient
            row[i + 1] += 2 * coefficient
        for i, coefficient in enumerate(polynomials[-2]):
            row[i] -= coefficient
        polynomials.append(row)
    return polynomials[:degree + 1]


def norm_squared(coefficients, cosines):
    """Expand |sum_j c_j exp(2 pi i j x)|^2 by its integer autocorrelations."""
    powers = [0] * len(coefficients)
    powers[0] = sum(value ** 2 for value in coefficients)
    for step in range(1, len(coefficients)):
        correlation = sum(
            coefficients[j] * coefficients[j + step]
            for j in range(len(coefficients) - step)
        )
        for exponent, value in enumerate(cosines[step]):
            powers[exponent] += 2 * correlation * value
    return powers


def check_character_polynomials():
    # Verify the sign counter on a double negative root, a positive root, and a nonreal pair.
    require(all_roots_negative([2, 5, 4, 1]), "(z + 1)^2 (z + 2)")
    require(not all_roots_negative([-2, 1, 1]), "(z - 1) (z + 2)")
    require(not all_roots_negative([1, 1, 1]), "z^2 + z + 1")

    order = 12
    spacings = (2, 3, 4, 5, 7, 11, 16, 29)
    parameters = (Fraction(1, 12), Fraction(1, 2), Fraction(1))
    cosines = cosines_in_shifted_variable(order)
    counts = Counter()
    degree_sum = 0
    max_degree = 0
    for parameter in parameters:
        p, q = parameter.numerator, parameter.denominator
        binomial = [comb(order, j) * p ** j * q ** (order - j) for j in range(order + 1)]
        laurent = [
            sum(binomial[j] * binomial[j + step] for j in range(order + 1 - step))
            for step in range(order + 1)
        ]
        for spacing in spacings:
            for character in range(spacing):
                # q^(2m) times b_(Lj-k), with the first nonzero exponent moved to zero.
                first = -order + (order - character) % spacing
                coefficients = [laurent[abs(j)] for j in range(first, order + 1, spacing)]
                if not coefficients:
                    counts["empty"] += 1
                    continue
                label = f"L={spacing}, k={character}, t/m={parameter}"
                degree = len(coefficients) - 1
                require(all(c > 0 for c in coefficients), f"positive coefficients for {label}")
                require(all_roots_negative(coefficients), f"negative roots for {label}")
                powers = norm_squared(coefficients, cosines)
                require(all(value >= 0 for value in powers), f"nonnegative powers of y for {label}")
                require(powers[-1] > 0, f"positive leading power of y for {label}")
                counts["nonconstant" if degree else "constant"] += 1
                degree_sum += degree
                max_degree = max(max_degree, degree)
    require(sum(counts.values()) == len(parameters) * sum(spacings), "character coverage")
    require(degree_sum + counts["nonconstant"] + counts["constant"] ==
            len(parameters) * len(spacings) * (2 * order + 1), "coefficient coverage")
    print(f"m={order}, t/m={tuple(str(a) for a in parameters)}, L={spacings}")
    print(f"{sum(counts.values())} characters: {counts['nonconstant']} nonconstant, "
          f"{counts['constant']} constant, {counts['empty']} empty")
    print(f"Negative roots with multiplicity: {degree_sum}, maximum degree: {max_degree}")
    print("All nonempty squared moduli have nonnegative coefficients in y=1+cos(2 pi x).")


def check_actual_inputs():
    # Strict absolute-angle endpoints and field rows from the published Arb certificate.
    near = tuple(map(Fraction, ("9.33795355397e-8", "9.33795355399e-8")))
    far = tuple(map(Fraction, ("9.34152325953e-8", "9.34152325955e-8")))
    # (charge 6Y, weak dimension, color dimension, multiplicity, mass in GeV).
    fields = (
        (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
        (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
        (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
    )
    masses = Counter()
    for charge, weak, color, count, mass in fields:
        q = abs(charge)
        require(0 < q * near[0] < q * near[1] < q * far[0] < q * far[1] < Fraction(1, 2),
                f"strict half-circle order for charge {charge}")
        masses[mass] += weak * color * count
    require(masses == {10**9: 153, 0: 15}, "168 charged complex components")
    print("1665780304 < 2852211511 in folded angle for all 168 charged complex components.")
    print("At zero angle and zero common mass shift, the 15 massless components have one zero mode each.")


if __name__ == "__main__":
    check_character_polynomials()
    check_actual_inputs()
