"""Exact symbol fixtures for the curved LRS dust transport calculation."""

from fractions import Fraction as F

SCALAR_SPEED_SQUARED = F(7, 25)


def matvec(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def row_times(row, matrix):
    return tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*matrix))


def check_equal_order():
    # Remove the common real transport speed. The density off-diagonal remains.
    shifted = ((F(0), F(0)), (-F(3, 5), F(0)))
    first = matvec(shifted, (1, 0))
    assert first == (0, -F(3, 5))
    assert matvec(shifted, first) == (0, 0)


def check_gap_shear():
    wave = ((F(0), F(1)), (SCALAR_SPEED_SQUARED, F(0)))
    transport = -F(1, 4)
    forcing = (F(3, 7), -F(2, 9))
    shifted = tuple(
        tuple(value - (transport if i == j else 0) for j, value in enumerate(row))
        for i, row in enumerate(wave)
    )
    a, b = shifted[0]
    c, d = shifted[1]
    determinant = a * d - b * c
    assert determinant != 0
    inverse = ((d / determinant, -b / determinant), (-c / determinant, a / determinant))
    shear = row_times(forcing, inverse)
    assert row_times(shear, shifted) == forcing
    assert tuple(x + transport*y - z for x, y, z in zip(
        forcing, shear, row_times(shear, wave)
    )) == (0, 0)


def check_resonance():
    c_squared = SCALAR_SPEED_SQUARED
    c2 = F(7, 2)
    alpha = F(1)
    shift_coefficient_over_speed = -2 * (1 + c2) / c2
    lapse = -2 / alpha
    contraction = -2 * lapse + 2 * c_squared * shift_coefficient_over_speed
    assert contraction == F(64, 25)

    # A gauge covector (A/c_s, B) gives the following three weighted terms.
    for gauge_a, gauge_b in ((F(2), F(3)), (-F(4, 7), F(5, 9))):
        gauge_h00 = -2 * gauge_a
        twice_speed_h0e = 2 * (gauge_a - c_squared * gauge_b)
        speed_squared_hee = c_squared * 2 * gauge_b
        assert gauge_h00 + twice_speed_h0e + speed_squared_hee == 0

    force = (1 - c_squared) * contraction / 2
    assert force == F(576, 625)
    # Restricted to the physical scalar eigenvector and its dust response,
    # subtracting the common speed leaves this actual resonant block.
    shifted = ((F(0), F(0)), (force, F(0)))
    first = matvec(shifted, (1, 0))
    assert first == (0, force)
    assert matvec(shifted, first) == (0, 0)
    assert (c_squared / (1 - c_squared)) == F(7, 18)


def main():
    check_equal_order()
    check_gap_shear()
    check_resonance()
    print("The nonresonant shear diagonalizes the staggered test block.")
    print("Scalar resonance gives contraction 64/25 and nonzero force 576/625.")
    print("The equal-order and resonant staggered fixtures both have a Jordan chain.")


if __name__ == "__main__":
    main()
