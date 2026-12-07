from fractions import Fraction as Q


def check_contacts():
    for c2 in (Q(1, 4), Q(3, 5), Q(1, 20)):
        inertia = 2 * (2 + 3 * c2) / c2
        scalar_contact = Q(2, 3) / c2 - inertia / 6
        momentum_squared = Q(5, 7)
        shift_vertex_squared = momentum_squared / 2
        shift_hessian = momentum_squared / 2
        transverse_contact = -shift_vertex_squared / shift_hessian
        tensor_contact = -Q(1)
        assert scalar_contact == transverse_contact == tensor_contact == -1


def quartic_projector_coefficients():
    # For an iiii component put u=n_i². Each entry is quadratic in u.
    def diagonal_components(u):
        perpendicular = 1 - u
        return (perpendicular**2 / 2, 2 * u * perpendicular, Q(3, 2) * (u - Q(1, 3))**2)

    low = diagonal_components(Q(0))
    middle = diagonal_components(Q(1, 2))
    high = diagonal_components(Q(1))
    for row in (low, middle, high):
        assert sum(row) == Q(2, 3)
    return tuple(2 * (a - 2 * b + c) for a, b, c in zip(low, middle, high))


def check_slopes():
    alpha, c2 = Q(1, 2), Q(1, 4)
    fields = ((Q(1, 4), Q(1, 2)), (Q(1, 2), Q(1, 2)))
    assert sum(weight / mass for mass, weight in fields) == (2 - alpha) / alpha
    inertia = 2 * (2 + 3 * c2) / c2
    h_squared = 4 / (inertia * alpha)
    c_scalar_squared = h_squared * (2 - alpha) / 2
    quartic_coefficients = quartic_projector_coefficients()
    assert quartic_coefficients == (Q(1, 2), Q(-2), Q(3, 2))
    for laplace_squared in (Q(1, 5), Q(1), Q(7)):
        moment = sum(weight / (laplace_squared + mass) for mass, weight in fields)
        response = moment / (1 + moment)
        slope_2 = 1 / laplace_squared
        slope_1 = 1 / (2 * alpha * laplace_squared * (1 + moment))
        slope_0 = inertia / 6 * (c_scalar_squared - h_squared * response) / laplace_squared
        assert 0 < slope_0 and 0 < slope_1
        assert sum(weight * slope for weight, slope in zip(
            quartic_coefficients, (slope_2, slope_1, slope_0)
        )) == 0


def check_shell_moments():
    radii = (Q(1), Q(2), Q(3))
    masses = (Q(5), Q(-8), Q(3))
    assert sum(masses) == 0
    assert sum(mass * radius**2 for mass, radius in zip(masses, radii)) == 0

    def scaled_newton(radius):
        return sum(mass / max(radius, shell) for mass, shell in zip(masses, radii))

    assert scaled_newton(Q(1, 2)) != 0
    assert scaled_newton(Q(3)) == scaled_newton(Q(9)) == 0

    # For one shell of radius a, integrate r²/max(r,a) over the common support ball.
    outer = radii[-1]
    potential_mass = sum(
        mass * (radius**2 / 3 + (outer**2 - radius**2) / 2)
        for mass, radius in zip(masses, radii)
    )
    assert potential_mass == 0


if __name__ == "__main__":
    check_contacts()
    check_slopes()
    check_shell_moments()
    print("Exact shear contact, quartic cancellation and two radial moments verified.")
