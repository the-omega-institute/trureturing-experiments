from fractions import Fraction as Q


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def transform(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def form_factors(p, q, energy_p, energy_q, overlap, gradient, mass):
    lagrangian = -energy_p * energy_q * overlap + dot(p, q) * gradient - mass
    time_time = -2 * energy_p * energy_q * overlap - lagrangian
    time_space = tuple(
        -(energy_p * qi + energy_q * pi) * gradient for pi, qi in zip(p, q)
    )
    current = tuple(
        (energy_p * qi + energy_q * pi) * (overlap - gradient)
        for pi, qi in zip(p, q)
    )
    spatial = tuple(
        tuple(
            (lagrangian if i == j else 0) - gradient * (pi * qj + qi * pj)
            for j, (pj, qj) in enumerate(zip(p, q))
        )
        for i, (pi, qi) in enumerate(zip(p, q))
    )
    return time_time, time_space, spatial, current


def ward_contractions(p, q, energy_p, energy_q, factors):
    total_momentum = tuple(pi + qi for pi, qi in zip(p, q))
    total_energy = energy_p + energy_q
    time_time, time_space, spatial, current = factors
    temporal_ward = total_energy * time_time - dot(total_momentum, time_space)
    spatial_ward = tuple(
        total_energy * (momentum - response) - dot(total_momentum, stress)
        for momentum, response, stress in zip(time_space, current, spatial)
    )
    return temporal_ward, spatial_ward


def check_ward(p, q, energy_p, energy_q, overlap, gradient, mass):
    factors = form_factors(p, q, energy_p, energy_q, overlap, gradient, mass)
    residual_p = energy_p**2 * overlap - dot(p, p) * gradient - mass
    residual_q = energy_q**2 * overlap - dot(q, q) * gradient - mass
    time, space = ward_contractions(p, q, energy_p, energy_q, factors)
    assert time == -energy_q * residual_p - energy_p * residual_q
    assert space == tuple(-qi * residual_p - pi * residual_q for pi, qi in zip(p, q))
    return factors, (time, space)


def main():
    radius_sq = Q(13, 16)
    gradient_matrix = ((Q(1, 4), 0), (0, Q(3, 4)))
    radial_matrix = ((Q(5, 2), Q(3, 2)), (Q(3, 2), Q(5, 2)))
    mass_matrix = tuple(
        tuple(radial - radius_sq * gradient for radial, gradient in zip(a, b))
        for a, b in zip(radial_matrix, gradient_matrix)
    )

    # These vectors have norm sqrt(2), so each bilinear uses a factor of 1/2.
    heavy, light = (1, 1), (1, -1)
    energy_h, energy_l = 2, 1
    for vector, energy in ((heavy, energy_h), (light, energy_l)):
        assert transform(radial_matrix, vector) == tuple(energy**2 * x for x in vector)
    overlap = Q(dot(heavy, light), 2)
    gradient = dot(heavy, transform(gradient_matrix, light)) / 2
    mass = dot(heavy, transform(mass_matrix, light)) / 2
    assert gradient == -Q(1, 4)

    momentum = (Q(3, 4), Q(1, 2), 0)
    opposite = tuple(-value for value in momentum)
    oblique = (0, Q(1, 2), Q(3, 4))
    for q in (opposite, oblique):
        assert dot(momentum, momentum) == dot(q, q) == radius_sq
        factors, ward = check_ward(momentum, q, energy_h, energy_l, overlap, gradient, mass)
        assert ward == (0, (0, 0, 0))
        if q == opposite:
            _, time_space, _, current = factors
            assert time_space == current == tuple(gradient * value for value in momentum)
            assert any(time_space)

    # Unequal, off-shell momenta exercise both nonzero residual coefficients.
    check_ward(momentum, (Q(1, 5), -Q(1, 3), Q(2, 3)), Q(5, 2), Q(7, 4),
               Q(1, 7), -Q(2, 5), Q(3, 11))

    slope_over_r = sum(
        dot(vector, transform(gradient_matrix, vector)) / (2 * energy)
        for vector, energy in ((heavy, energy_h), (light, energy_l))
    )
    assert slope_over_r == Q(3, 4)
    # The solid-angle average gives 1/3. The Fourier phase-space factor is 1/(16 pi^2).
    pi_weight_over_r = radius_sq * (energy_h - energy_l)**2 * gradient**2 / (
        12 * energy_h * energy_l * slope_over_r
    )
    assert pi_weight_over_r == Q(13, 4608)
    commutator = mass_matrix[0][1] * (gradient_matrix[1][1] - gradient_matrix[0][0])
    assert abs(gradient * (energy_h**2 - energy_l**2)) == abs(commutator) == Q(3, 4)
    print("Joint Ward contractions vanish on both exact shells.")
    print("At Omega=3, pi times each diagonal cut divided by r =", pi_weight_over_r)


if __name__ == "__main__":
    main()
