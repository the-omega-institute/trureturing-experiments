from fractions import Fraction as Q


def check_constraints():
    c2, c14, coupling = Q(1, 4), Q(1, 2), Q(1, 2)
    velocity, psi, sigma = Q(3, 8), Q(-2, 3), Q(3, 5)
    # M_P²=2 gives M_P sqrt(c14)=1 in the lapse fixture.
    shift_laplacian = (2 + 3 * c2) * velocity / c2
    kinetic = -(6 + 9 * c2) * velocity**2
    kinetic += (4 + 6 * c2) * velocity * shift_laplacian - c2 * shift_laplacian**2
    coefficient = 2 * (2 + 3 * c2) / c2
    assert kinetic == coefficient * velocity**2

    lapse_source = 2 * psi + coupling * sigma / 2
    lapse = -lapse_source / c14
    lapse_terms = c14 * lapse**2 + 2 * lapse_source * lapse
    assert c14 * lapse + lapse_source == 0
    assert lapse_terms == -lapse_source**2 / c14
    return coefficient, c14, coupling


def check_stiffness(coefficient, c14, coupling):
    scalar_speed = 2 * (2 - c14) / (coefficient * c14)
    mediator_speed = Q(1, 2)
    threshold = c14 * coupling**2 / (2 - c14)
    assert scalar_speed == Q(3, 11) and threshold == Q(1, 12)

    momentum_squared = Q(1, 64)
    for mass in (Q(1, 4), threshold, Q(1, 16)):
        diagonal_product = scalar_speed * momentum_squared
        diagonal_product *= mediator_speed * momentum_squared + mass + coupling**2
        mixing_square = 4 * coupling**2 * momentum_squared / (coefficient * c14)
        determinant = diagonal_product - mixing_square
        assert determinant == scalar_speed * momentum_squared * (
            mediator_speed * momentum_squared + mass - threshold
        )
        assert (determinant > 0) == (mass >= threshold)
        if mass == threshold:
            assert determinant == scalar_speed * mediator_speed * momentum_squared**2


def check_transverse_rest():
    mass, coupling = Q(1, 4), Q(1, 2)
    frequency_squared = Q(1, 8)
    inverse = -frequency_squared - coupling**2 * frequency_squared / (mass - frequency_squared)
    full_determinant = -frequency_squared * (mass - frequency_squared)
    full_determinant -= coupling**2 * frequency_squared
    assert inverse == full_determinant / (mass - frequency_squared)
    assert inverse == Q(-3, 8)
    assert coupling**2 * mass > 0
    shifted_pole = mass + coupling**2
    rest_weight = mass / shifted_pole
    gapped_weight = coupling**2 / shifted_pole
    propagator = 1 / inverse
    assert propagator == -rest_weight / frequency_squared + gapped_weight / (shifted_pole - frequency_squared)
    assert rest_weight + gapped_weight == 1


if __name__ == "__main__":
    check_stiffness(*check_constraints())
    check_transverse_rest()
    print("Exact lapse and shift reduction, scalar threshold and nonzero rest inverse cut verified.")
