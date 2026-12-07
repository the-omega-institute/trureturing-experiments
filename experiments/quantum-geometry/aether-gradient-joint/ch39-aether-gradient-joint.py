from fractions import Fraction as Q


def check_expansion():
    alpha, c2 = Q(1, 2), Q(2, 5)
    scalar_inertia = 2 * (2 + 3 * c2) / c2
    inertia_root = Q(4)
    assert inertia_root**2 == scalar_inertia
    theta_vertex = -2 / (c2 * inertia_root)
    shear_vertex = -inertia_root / 2
    self_contact = 1 / c2 - theta_vertex**2
    mixed_contact = 1 / c2 - theta_vertex * shear_vertex
    assert self_contact == 3 / (2 + 3 * c2)
    assert mixed_contact == 0

    # A stable mediator at the boundary, with β²/M² equal to three.
    beta_squared, mass_squared, speed_squared = Q(1, 2), Q(1, 6), Q(1, 2)
    assert beta_squared / mass_squared == (2 - alpha) / alpha
    laplace_squared = Q(3, 2)
    for momentum_squared in (Q(0), Q(1, 5)):
        moment = beta_squared / (laplace_squared + mass_squared + speed_squared * momentum_squared)
        mediator = moment / (1 + moment)
        h_squared = 4 / (scalar_inertia * alpha)
        effective_speed_squared = h_squared * ((2 - alpha) / 2 - mediator)
        inverse = laplace_squared + effective_speed_squared * momentum_squared
        remainder = 1 - laplace_squared / inverse
        assert remainder == effective_speed_squared * momentum_squared / inverse
        assert (remainder == 0) == (momentum_squared == 0)


def check_curl():
    k = (Q(1, 3), Q(-1, 2), Q(2, 3))
    source = (Q(1, 2), Q(2, 5), Q(-3, 4))
    length_squared = sum(value**2 for value in k)
    divergence = sum(a * b for a, b in zip(k, source))
    projected = tuple(value - divergence * component / length_squared
                      for value, component in zip(source, k))

    def curl_without_i(value):
        return (k[1] * value[2] - k[2] * value[1],
                k[2] * value[0] - k[0] * value[2],
                k[0] * value[1] - k[1] * value[0])

    assert curl_without_i(projected) == curl_without_i(source)
    assert curl_without_i(k) == (0, 0, 0)


if __name__ == "__main__":
    check_expansion()
    check_curl()
    print("Exact expansion contact, shared shift cancellation and twist projection check passed.")
