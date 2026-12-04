#!/usr/bin/env python3
"""Certify the two-comparison shift on spins 2 through 48 using integers."""

from math import comb


DENOMINATOR = 15625
SHIFT_NUMERATOR = 14302
DYADIC_SCALE = 1 << 32
QUATERNION_NUMERATORS = (
    (14050, -2700, 6150, 1275),
    (14050, 2571, 4428, 4530),
)

Gaussian = tuple[int, int]
GaussianMatrix = list[list[Gaussian]]


def multiply(left: Gaussian, right: Gaussian) -> Gaussian:
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c


def linear_powers(a: Gaussian, b: Gaussian, degree: int) -> list[list[Gaussian]]:
    """List the coefficients of (a X + b Y)^k in increasing Y degree."""
    powers = [[(1, 0)]]
    for exponent in range(1, degree + 1):
        coefficients = [(0, 0)] * (exponent + 1)
        for i, value in enumerate(powers[-1]):
            real, imag = multiply(a, value)
            old_real, old_imag = coefficients[i]
            coefficients[i] = old_real + real, old_imag + imag
            real, imag = multiply(b, value)
            old_real, old_imag = coefficients[i + 1]
            coefficients[i + 1] = old_real + real, old_imag + imag
        powers.append(coefficients)
    return powers


def add_symmetric_power(
    total: GaussianMatrix, degree: int, quaternion: tuple[int, int, int, int]
) -> None:
    w, x, y, z = quaternion
    first = linear_powers((w, x), (-y, z), degree)
    second = linear_powers((y, z), (w, -x), degree)
    for column in range(degree + 1):
        for i, left in enumerate(first[degree - column]):
            for j, right in enumerate(second[column]):
                real, imag = multiply(left, right)
                old_real, old_imag = total[i + j][column]
                total[i + j][column] = old_real + real, old_imag + imag


def rounded_certificate(spin: int) -> GaussianMatrix:
    degree = 2 * spin
    size = degree + 1
    binomial = [comb(degree, j) for j in range(size)]
    # Multiply rows and columns by these factors. The Gram entries are reciprocal binomials.
    balance = [1 << ((value.bit_length() - 1) // 2) for value in binomial]
    total = [[(0, 0)] * size for _ in range(size)]
    for w, x, y, z in QUATERNION_NUMERATORS:
        add_symmetric_power(total, degree, (w, x, y, z))
        add_symmetric_power(total, degree, (w, -x, -y, -z))

    power = DENOMINATOR**degree
    diagonal_shift = 4 * SHIFT_NUMERATOR * (power // DENOMINATOR)
    certificate = [[(0, 0)] * size for _ in range(size)]
    for row in range(size):
        divisor = 4 * power * binomial[row]
        for column in range(row, size):
            real, imag = total[row][column]
            transpose_real, transpose_imag = total[column][row]
            if (
                real * binomial[column] != transpose_real * binomial[row]
                or imag * binomial[column] != -transpose_imag * binomial[row]
            ):
                raise ArithmeticError(f"spin {spin}: Haar form is not Hermitian")

            multiplier = DYADIC_SCALE * balance[row] * balance[column]
            shifted_real = (diagonal_shift if row == column else 0) - real
            rounded_real = (multiplier * shifted_real) // divisor
            rounded_imag = (-multiplier * imag) // divisor
            # Entrywise rounding contributes less than sqrt(2) * size in operator norm.
            if row == column:
                rounded_real -= 2 * size
            certificate[row][column] = rounded_real, rounded_imag
            certificate[column][row] = rounded_real, -rounded_imag
    return certificate


def check_leading_minors(matrix: GaussianMatrix, spin: int) -> int:
    """Perform fraction-free Bareiss elimination over the Gaussian integers."""
    size = len(matrix)
    previous = 1
    for k in range(size):
        pivot, imag_pivot = matrix[k][k]
        if imag_pivot != 0 or pivot <= 0:
            raise ArithmeticError(f"spin {spin}: principal minor {k + 1} is not positive real")
        for row in range(k + 1, size):
            for column in range(row, size):
                real, imag = matrix[row][column]
                cross_real, cross_imag = multiply(matrix[row][k], matrix[k][column])
                real, real_remainder = divmod(pivot * real - cross_real, previous)
                imag, imag_remainder = divmod(pivot * imag - cross_imag, previous)
                if real_remainder or imag_remainder:
                    raise ArithmeticError(f"spin {spin}: inexact division at pivot {k + 1}")
                matrix[row][column] = real, imag
                matrix[column][row] = real, -imag
        previous = pivot
    return size


def main() -> None:
    for quaternion in QUATERNION_NUMERATORS:
        if sum(value * value for value in quaternion) != DENOMINATOR**2:
            raise ArithmeticError("quaternion normalization failed")

    positive_minors = 0
    for spin in range(2, 49):
        positive_minors += check_leading_minors(rounded_certificate(spin), spin)
        if spin % 4 == 0:
            print(f"Certified through spin {spin}", flush=True)
    print(f"Spins 2–48: {positive_minors} positive leading principal minors")


if __name__ == "__main__":
    main()
