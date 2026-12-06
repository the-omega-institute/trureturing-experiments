"""Exact parity moments and numerical checks of the infrared integrals."""

from itertools import product
from math import cos, log, pi, sin, sqrt
from fractions import Fraction


PARITIES = tuple(product(range(2), repeat=3))
ORIGIN = (0, 0, 0)


def parity_sums(source):
    return tuple(
        sum(weight for site, weight in source.items()
            if tuple(coordinate % 2 for coordinate in site) == parity)
        for parity in PARITIES
    )


def squared_corner_moment(left, right):
    difference = tuple(a - b for a, b in zip(parity_sums(left), parity_sums(right)))
    walsh_values = tuple(
        sum((-1)**sum(s * r for s, r in zip(corner, parity)) * value
            for parity, value in zip(PARITIES, difference))
        for corner in PARITIES
    )
    parity_norm_squared = sum(value**2 for value in difference)
    assert sum(value**2 for value in walsh_values) == 8 * parity_norm_squared
    return parity_norm_squared


def midpoint_integrals(width, time):
    # Set alpha = c = g = 1 in coarse coordinates.
    angles = tuple(-pi + 2 * pi * (index + 0.5) / width for index in range(width))
    entries = tuple((4 * sin(angle / 2)**2, 2 * (1 - cos(angle))) for angle in angles)
    static_different = 0.0
    static_same = 0.0
    dynamic_different = 0.0
    dynamic_same = 0.0
    for eigen_x, dipole_weight in entries:
        for eigen_y, _ in entries:
            for eigen_z, _ in entries:
                frequency = sqrt(eigen_x + eigen_y + eigen_z)
                kernel = frequency**-3
                phase_loss = 2 * sin(time * frequency / 2)**2
                static_different += kernel
                static_same += kernel * dipole_weight / 2
                dynamic_different += kernel * phase_loss
                dynamic_same += kernel * phase_loss * dipole_weight / 2
    return tuple(
        value / width**3
        for value in (static_different, static_same, dynamic_different, dynamic_same)
    )


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    impulse = {ORIGIN: 1}
    different_parity = {(1, 0, 0): 1}
    same_parity = {(2, 0, 0): 1}
    balanced = dict.fromkeys(PARITIES, Fraction(1, 8))
    assert squared_corner_moment(impulse, different_parity) == 2
    assert squared_corner_moment(impulse, same_parity) == 0
    assert squared_corner_moment(impulse, balanced) == Fraction(7, 8)
    print("Exact parity differences have squared norms 2, 0 and 7/8.")

    rows = [midpoint_integrals(width, time=8) for width in (16, 32, 64)]
    for width, row in zip((16, 32, 64), rows):
        static_different, static_same, dynamic_different, dynamic_same = row
        print(f"width={width}: cutoff norms ({static_different:.6f}, {static_same:.6f}), "
              f"dynamic exponents ({dynamic_different:.6f}, {dynamic_same:.6f})")
    expected_log_increment = log(2) / (2 * pi**2)
    observed_log_increment = rows[-1][0] - rows[-2][0]
    assert abs(observed_log_increment - expected_log_increment) < expected_log_increment / 20
    assert abs(rows[-1][1] - rows[-2][1]) < observed_log_increment / 20
    assert all(abs(rows[-1][index] - rows[-2][index]) < 0.01 for index in (2, 3))


if __name__ == "__main__":
    main()
