from fractions import Fraction as Q


def inverse_moment(atoms, momentum_squared, frequency_squared=0):
    return sum(
        weight / (mass + speed * momentum_squared - frequency_squared)
        for mass, speed, weight in atoms
    )


def main():
    alpha = Q(1, 2)
    scalar_inertia = Q(22)
    budget = (2 - alpha) / alpha
    mixing_squared = 4 / (scalar_inertia * alpha)
    scalar_speed_squared = mixing_squared * (2 - alpha) / 2
    atoms = ((Q(1, 4), Q(1, 2), Q(1, 2)), (Q(1, 2), Q(3, 4), Q(1, 2)))
    assert inverse_moment(atoms, 0) == budget == 3
    momentum_squared = Q(1, 1000)
    moment = inverse_moment(atoms, momentum_squared)
    assert moment < budget

    too_heavy_coupling = ((Q(1, 4), Q(1, 2), Q(3, 4)), atoms[1])
    violating_moment = inverse_moment(too_heavy_coupling, momentum_squared)
    assert violating_moment > budget
    # For X_j = 1 / T_j the reduced form is R − R²/R_*.
    assert violating_moment - violating_moment**2 / budget < 0

    correction = sum(weight * speed / mass**2 for mass, speed, weight in atoms)
    soft_coefficient = mixing_squared * correction / (1 + budget)**2
    assert soft_coefficient == Q(1, 8)

    def scalar_inverse(w):
        response = inverse_moment(atoms, momentum_squared, w)
        return scalar_speed_squared * momentum_squared - w \
            - mixing_squared * momentum_squared * response / (1 + response)

    leading = soft_coefficient * momentum_squared**2
    assert scalar_inverse(Q(99, 100) * leading) > 0
    assert scalar_inverse(Q(101, 100) * leading) < 0
    print("Exact scalar moment bound, negative direction and soft-pole bracket verified.")


if __name__ == "__main__":
    main()
