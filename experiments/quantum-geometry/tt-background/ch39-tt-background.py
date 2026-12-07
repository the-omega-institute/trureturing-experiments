"""Exact rational checks of the frozen TT and light-scalar principal symbol."""

from fractions import Fraction as Q


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def diagonal(x, y, z):
    return ((x, 0, 0), (0, y, 0), (0, 0, z))


def bilinear(left, matrix, right):
    return sum(a * dot(row, right) for a, row in zip(left, matrix))


def polarizations(first, second):
    plus = tuple(tuple(a * b - c * d for b, d in zip(first, second))
                 for a, c in zip(first, second))
    cross = tuple(tuple(a * d + c * b for b, d in zip(first, second))
                  for a, c in zip(first, second))
    return plus, cross


def determinant(matrix):
    first, second, third = matrix
    return (
        first[0] * (second[1] * third[2] - second[2] * third[1])
        - first[1] * (second[0] * third[2] - second[2] * third[0])
        + first[2] * (second[0] * third[1] - second[1] * third[0])
    )


def squared_speed_offset(hessian, direction, first, second, coupling):
    assert dot(direction, direction) == dot(first, first) == dot(second, second) == 1
    assert dot(direction, first) == dot(direction, second) == dot(first, second) == 0
    plus, cross = polarizations(first, second)
    d_plus, d_cross = (
        coupling * Q(1, 2) * sum(dot(row, entry) for row, entry in zip(pol, hessian))
        for pol in (plus, cross)
    )
    # The two rational TT tensors have squared norm two. The matter coordinate has norm one.
    offset_squared = Q(1, 2) * (d_plus**2 + d_cross**2)
    for speed_squared in (Q(0), Q(1, 2), Q(1), Q(2)):
        diagonal_factor = 1 - speed_squared
        pencil = (
            (2 * diagonal_factor, 0, d_plus),
            (0, 2 * diagonal_factor, d_cross),
            (d_plus, d_cross, diagonal_factor),
        )
        assert determinant(pencil) == 4 * diagonal_factor * (diagonal_factor**2 - offset_squared)
    return offset_squared


def check_standing_wave():
    q, heavy_mass, amplitude = 1, 3, Q(1, 2)
    frequency_squared = q**2 + heavy_mass**2
    cosine, sine = Q(3, 5), Q(4, 5)
    assert cosine**2 + sine**2 == 1
    background_value = amplitude * cosine
    gradient_x = -amplitude * q * sine
    hessian_xx = -q**2 * background_value
    time_second_derivative = -frequency_squared * background_value
    assert time_second_derivative - hessian_xx + heavy_mass**2 * background_value == 0
    assert (gradient_x, hessian_xx) == (Q(-2, 5), Q(-3, 10))

    hessian = diagonal(hessian_xx, 0, 0)
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    transverse = squared_speed_offset(hessian, y, x, z, 1)
    aligned = squared_speed_offset(hessian, x, y, z, 1)
    oblique = squared_speed_offset(hessian, (cosine, sine, 0), (sine, -cosine, 0), z, 1)
    assert transverse == Q(9, 800) and 0 < transverse < 1
    assert aligned == 0
    assert oblique == Q(72, 15625)
    assert squared_speed_offset(diagonal(1, 1, 1), y, x, z, 1) == 0

    # In the quadratic term, the TT Fourier wave and the scalar pair sum to zero.
    # Transversality removes the contribution from the TT wave vector in the light gradient.
    plus, _ = polarizations(x, z)
    background = (q, 0, 0)
    for probe_number in (1, 5):
        probe = (0, probe_number, 0)
        light = tuple(-a - b for a, b in zip(background, probe))
        assert bilinear(background, plus, probe) == 0
        assert bilinear(background, plus, light) == -bilinear(background, plus, background)

    print("Squared offsets from unit squared speed are 9/800 transverse, 0 aligned, 72/15625 oblique.")


def check_vacuum_emission():
    incoming = (0, 4, 0)
    output = (Q(1, 2), 0, 0)
    outgoing = tuple(a - b for a, b in zip(incoming, output))
    assert 5**2 == 3**2 + dot(incoming, incoming)
    assert Q(9, 2)**2 == 2**2 + dot(outgoing, outgoing)
    assert 5 == Q(9, 2) + output[0]

    plus = diagonal(0, 1, -1)
    # Dividing the rational plus tensor by sqrt(2) gives unit polarization.
    stripped = Q(1, 2) * dot(output, output) * bilinear(incoming, plus, outgoing)
    assert stripped**2 / 2 == 2
    print("Vacuum transverse emission has unit-plus amplitude squared 2 at unit canonical coupling.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_standing_wave()
    check_vacuum_emission()
