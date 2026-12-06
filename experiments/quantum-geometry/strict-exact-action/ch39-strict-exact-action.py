"""Check the finite normal form and a strict-CFL mean charge in exact arithmetic."""

from fractions import Fraction


def chart(point, coupling):
    gauge, metric, complement, x, y = point
    dressed = complement - coupling * gauge * x
    return gauge, metric, dressed + coupling * metric * x, x, y


def inverse_chart(point, coupling):
    gauge, metric, normal, x, y = point
    dressed = normal - coupling * metric * x
    return gauge, metric, dressed + coupling * gauge * x, x, y


def normal_action(point, coupling):
    _, metric, normal, x, y = point
    return normal ** 2 / 2 + coupling * metric * (x ** 2 + y ** 2)


def action(point, coupling):
    return normal_action(chart(point, coupling), coupling)


def rotation(x, y, tangent):
    """The rotation with half-angle tangent supplied as an exact rational."""
    denominator = 1 + tangent ** 2
    cosine = (1 - tangent ** 2) / denominator
    sine = 2 * tangent / denominator
    return cosine * x - sine * y, sine * x + cosine * y


def transform(point, coupling, shift, tangent):
    gauge, metric, normal, x, y = chart(point, coupling)
    rotated = rotation(x, y, tangent)
    return inverse_chart((gauge + shift, metric, normal, *rotated), coupling)


def derivative_at_zero(polynomial):
    """The centered identity is exact through degree four."""
    return (8 * (polynomial(1) - polynomial(-1)) - (polynomial(2) - polynomial(-2))) / 12


def generator(point, coupling, nonconstant, constant):
    def numerator(parameter, coordinate):
        tangent = parameter * coupling * constant / 2
        term = transform(point, coupling, parameter * nonconstant, tangent)[coordinate]
        return (1 + tangent ** 2) * term

    # The denominator has derivative zero at the identity. Each numerator is
    # polynomial of degree at most three in the flow parameter.
    return tuple(derivative_at_zero(lambda s: numerator(s, j)) for j in range(len(point)))


def normal_gradient(point, coupling):
    def shifted(step, coordinate):
        return tuple(value + step if j == coordinate else value for j, value in enumerate(point))

    return tuple(
        derivative_at_zero(lambda step: normal_action(shifted(step, coordinate), coupling))
        for coordinate in range(len(point))
    )


def check_normal_form():
    point = tuple(map(Fraction, (2, 3, 5, 7, -4)))
    gauge, metric, complement, x, y = point
    coupling = Fraction(2, 5)
    assert inverse_chart(chart(point, coupling), coupling) == point
    assert action(point, 0) == complement ** 2 / 2

    expected_cubic = metric * (x ** 2 + y ** 2) + (metric - gauge) * complement * x
    assert derivative_at_zero(lambda kappa: action(point, kappa)) == expected_cubic
    assert expected_cubic == 230

    initial_shift = Fraction(-3, 2)
    second_shift = Fraction(5, 6)
    first_rotation = Fraction(1, 3)
    second_rotation = Fraction(-2, 5)
    composed_rotation = (first_rotation + second_rotation) / (1 - first_rotation * second_rotation)
    first = transform(point, coupling, initial_shift, first_rotation)
    second = transform(point, coupling, second_shift, second_rotation)
    composed = transform(point, coupling, initial_shift + second_shift, composed_rotation)
    assert first != point and second != point
    assert transform(first, coupling, second_shift, second_rotation) == composed
    assert transform(second, coupling, initial_shift, first_rotation) == composed
    assert action(first, coupling) == action(second, coupling) == action(composed, coupling) == action(point, coupling)

    nonconstant, constant = 3, -2
    expected_flat = (nonconstant, 0, 0, 0, 0)
    expected_first = (0, 0, nonconstant * x, -constant * y, constant * x)
    assert generator(point, Fraction(0), nonconstant, constant) == expected_flat
    first_coefficient = tuple(
        derivative_at_zero(lambda kappa: generator(point, Fraction(kappa), nonconstant, constant)[j])
        for j in range(len(point))
    )
    assert first_coefficient == expected_first
    assert generator(point, coupling, nonconstant, constant)[2] == (
        coupling * nonconstant * x + coupling ** 2 * constant * (metric - gauge) * y
    )

    critical = tuple(map(Fraction, (2, 3, 0, 0, 0)))
    kernel_probe = tuple(map(Fraction, (2, 0, 0, 7, -4)))
    complement_probe = tuple(map(Fraction, (2, 3, 5, 0, 0)))
    assert normal_gradient(critical, coupling) == (0, 0, 0, 0, 0)
    assert normal_gradient(kernel_probe, coupling) == (0, coupling * (x ** 2 + y ** 2), 0, 0, 0)
    assert normal_gradient(complement_probe, coupling) == (0, 0, complement, 0, 0)
    print(f"Exact model: supplied cubic {expected_cubic}, gauge coefficients, finite composition and critical equations verified.")


def check_strict_mean_charge():
    time_period = 6
    a_time, a_x, a_y, a_z = map(Fraction, (1, 2, 4, 4))
    cfl = sum((a_time / spacing) ** 2 for spacing in (a_x, a_y, a_z))
    assert cfl == Fraction(3, 8) < 1

    # At a vertex (t, j, 0, 0) the real scalar is (-1)^j cos(pi t / 3).
    field = tuple(map(Fraction, (1, Fraction(1, 2), Fraction(-1, 2),
                                 -1, Fraction(-1, 2), Fraction(1, 2))))

    def shift(time, amount):
        return field[(time + amount) % time_period]

    for time, value in enumerate(field):
        time_second = (shift(time, 1) - 2 * value + shift(time, -1)) / a_time ** 2
        space_second = -4 * value / a_x ** 2
        assert space_second == time_second

    # The spatial improvement in T_00 vanishes because this square is spatially constant.
    charge = sum(
        (value ** 2 - shift(time, 1) * shift(time, -1)) / (2 * a_time ** 2)
        for time, value in enumerate(field)
    ) / time_period
    # The two time angles have Fourier coefficients of magnitude 1/2 and sin² angle = 3/4.
    spectral_charge = 2 * Fraction(1, 2) ** 2 * Fraction(3, 4) / a_time ** 2
    assert charge == spectral_charge == Fraction(3, 8)
    print(f"Strict lattice: CFL {cfl}, nonconstant free scalar, mean T_00 {charge}.")


if __name__ == "__main__":
    check_normal_form()
    check_strict_mean_charge()
