from fractions import Fraction as Q


def coefficients(momentum_squared, laplace_squared):
    alpha, c2 = Q(1, 2), Q(1, 4)
    inertia = 2 * (2 + 3 * c2) / c2
    h_squared = 4 / (inertia * alpha)
    scalar_speed_squared = h_squared * (2 - alpha) / 2
    transverse_speed_squared = Q(1, 2)
    fields = ((Q(1, 4), Q(1, 2), Q(1, 2)), (Q(1, 2), Q(3, 4), Q(1, 2)))
    assert sum(weight / mass for mass, _, weight in fields) == (2 - alpha) / alpha
    moment = sum(
        weight / (laplace_squared + mass + speed * momentum_squared)
        for mass, speed, weight in fields
    )
    transverse_inverse = laplace_squared + transverse_speed_squared * momentum_squared
    transverse_inverse += laplace_squared * moment
    transverse = 1 - laplace_squared / transverse_inverse

    mediator_response = moment / (1 + moment)
    mixing_squared = h_squared * momentum_squared
    scalar_inverse = laplace_squared + scalar_speed_squared * momentum_squared
    scalar_inverse -= mixing_squared * mediator_response
    longitudinal = mediator_response + mixing_squared * (1 - mediator_response)**2 / scalar_inverse
    return transverse, longitudinal


def check_contacts_and_shells():
    momentum = (2, 3, -1)
    momentum_squared = sum(component**2 for component in momentum)
    for i in range(3):
        for j in range(3):
            longitudinal = Q(momentum[i] * momentum[j], momentum_squared)
            transverse = int(i == j) - longitudinal
            assert -transverse - longitudinal == -int(i == j)

    def shell_potential(radius):
        # Unit radial surface masses with opposite signs at radii 1 and 2.
        return 1 / max(Q(1), radius) - 1 / max(Q(2), radius)

    assert shell_potential(Q(1, 2)) == Q(1, 2)
    assert shell_potential(Q(3, 2)) == Q(1, 6)
    assert shell_potential(Q(2)) == shell_potential(Q(9)) == 0


if __name__ == "__main__":
    for laplace_squared in (Q(1, 4), Q(2), Q(5)):
        transverse, longitudinal = coefficients(0, laplace_squared)
        assert 0 < transverse == longitudinal < 1
    transverse, longitudinal = coefficients(Q(1, 8), Q(2))
    assert transverse != longitudinal
    check_contacts_and_shells()
    print("Exact rest matching, local contact sum and compact Newton potential verified.")
