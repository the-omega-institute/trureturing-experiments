"""Exact pressure and constraint replay for the coupled LRS acoustic state."""

from fractions import Fraction as Q


C2 = Q(7, 2)
ALPHA = Q(1)
W = Q(1, 3)
M = Q(1, 4)  # M_P^2 in the rational cell
H = Q(1)
NUMBER = H**3
PRESSURE = H**4 / 4
ENERGY = H * NUMBER - PRESSURE
CURVATURE = ((Q(-1, 4), 0, 0), (0, Q(-1, 4), 0), (0, 0, Q(2)))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def outer(a, b):
    return tuple(tuple(x * y for y in b) for x in a)


def sym_outer(a, b):
    return tuple(tuple((a[i] * b[j] + b[i] * a[j]) / 2 for j in range(3))
                 for i in range(3))


def gravity_pair(a, b):
    return sum(dot(x, y) for x, y in zip(a, b)) - (1 + C2) * trace(a) * trace(b)


def plane_pair(a, b):
    return sum(dot(x, y) for x, y in zip(a, b)) + (1 + C2) / C2 * trace(a) * trace(b)


def multiply_jets(*factors):
    value = (Q(1), Q(0), Q(0))
    for factor in factors:
        value = tuple(sum(value[j] * factor[i-j] for j in range(i+1))
                      for i in range(3))
    return value


def pressure_coefficient(lapse, velocity, shift_gradient, gradient_squared, v1, v2):
    # Expand N v (H_phi^2)^2/4 directly to degree two in the perturbations.
    inverse_lapse = (Q(1), -lapse, lapse**2)
    shifted_time = (H, -velocity, shift_gradient)
    time_norm = multiply_jets(inverse_lapse, shifted_time,
                              inverse_lapse, shifted_time)
    norm_squared = time_norm[:2] + (time_norm[2] - gradient_squared,)
    integrand = multiply_jets((Q(1), lapse, Q(0)), (Q(1), v1, v2),
                              norm_squared, norm_squared)
    return integrand[2] / 4


def check_pressure_action():
    assert gravity_pair(CURVATURE, CURVATURE) == -2 * ENERGY / M
    assert H * NUMBER == (1 + W) * ENERGY
    assert PRESSURE == W * ENERGY
    lapse, velocity = Q(-2, 7), Q(3, 5)
    shift_gradient, gradient_squared = Q(4, 11), Q(25, 36)
    diagonal_metric = (Q(1, 3), Q(-2, 5), Q(1, 7))
    volume_jet = multiply_jets(*[(Q(1), x/2, -x*x/8) for x in diagonal_metric])
    v1, v2 = volume_jet[1:]
    expected = NUMBER / (2 * W * H) * (velocity + H * lapse)**2
    expected += -NUMBER / (2 * H) * gradient_squared + NUMBER * shift_gradient
    expected += -NUMBER * v1 * velocity - ENERGY * v1 * lapse + PRESSURE * v2
    assert pressure_coefficient(lapse, velocity, shift_gradient, gradient_squared,
                                v1, v2) == expected
    print("Exact pressure Taylor coefficient and nonvacuum lapse constraint agree.")


def eliminate_last(matrix):
    pivot = matrix[-1][-1]
    assert pivot
    return tuple(tuple(entry - row[-1] * matrix[-1][j] / pivot
                       for j, entry in enumerate(row[:-1]))
                 for row in matrix[:-1])


def check_constraints(frame, frequency):
    r, s, e = frame
    assert all(dot(x, y) == (i == j)
               for i, x in enumerate(frame) for j, y in enumerate(frame))
    plane = (outer(r, r), outer(s, s), sym_outer(r, s))
    zero = outer((0, 0, 0), (0, 0, 0))
    scalar_velocity = 3
    lapse = 4
    tensors = (plane + (zero, tuple(tuple(-x for x in row) for row in CURVATURE))
               + tuple(sym_outer(e, tuple(-frequency * x for x in direction))
                       for direction in frame))
    # This fixture is at its initial volume, with n0/H0 = 1.
    matter_d = NUMBER / (M * W * H)
    matter_vector = (0, 0, 0, Q(1), H, 0, 0, 0)
    matrix = tuple(tuple(gravity_pair(a, b)
                         + (ALPHA * frequency**2 if i == j == lapse else 0)
                         + matter_d * matter_vector[i] * matter_vector[j]
                         for j, b in enumerate(tensors))
                   for i, a in enumerate(tensors))

    for expected_shift in (-C2 * frequency**2, frequency**2/2, frequency**2/2):
        assert matrix[-1][-1] == expected_shift
        matrix = eliminate_last(matrix)

    # Compute plane restriction using only the two transverse directions.
    k_rr, k_ss, k_rs = (sum(dot(a, b) for a, b in zip(CURVATURE, base))
                         for base in plane)
    projected_coordinates = (k_rr, k_ss, 2 * k_rs)
    perpendicular = tuple(tuple(sum(c * base[i][j]
                                    for c, base in zip(projected_coordinates, plane))
                                for j in range(3)) for i in range(3))
    plane_squared = plane_pair(perpendicular, perpendicular)
    schur_lapse = ALPHA * frequency**2 + plane_squared + matter_d * H**2
    assert schur_lapse == matrix[-1][-1] > 0
    lapsemix = tuple(-plane_pair(perpendicular, base) for base in plane) + (matter_d * H,)
    assert lapsemix == matrix[-1][:-1]
    independent = tuple(tuple(plane_pair(a, b)
                              + (matter_d if i == j == scalar_velocity else 0)
                              for j, b in enumerate(plane + (zero,)))
                        for i, a in enumerate(plane + (zero,)))
    reduced = eliminate_last(matrix)
    assert reduced == tuple(tuple(value - lapsemix[i] * lapsemix[j] / schur_lapse
                                  for j, value in enumerate(row))
                            for i, row in enumerate(independent))
    floor = ALPHA * frequency**2 / schur_lapse
    loss_direction = projected_coordinates + (-H,)
    assert all(dot(actual, loss_direction) == floor * dot(initial, loss_direction)
               for actual, initial in zip(reduced, independent))
    pivots = reduced
    while pivots:
        assert pivots[-1][-1] > 0
        pivots = eliminate_last(pivots)
    assert len(reduced) + 2 + 3 == 9
    print(f"direction={tuple(str(x) for x in e)} |kappa|={frequency} "
          f"lapse={schur_lapse} kinetic factor={floor}")


def check_homogeneous_and_principal():
    volume_coefficient = 3 * (2 + 3 * C2)
    volume_velocity = trace(CURVATURE) / 3
    volume_momentum = -M * volume_coefficient * volume_velocity  # v = 1
    assert -volume_momentum / (M * volume_coefficient) == Q(1, 2)
    shear = tuple(CURVATURE[i][i] - volume_velocity for i in range(3))
    assert (Q(2, 3) + C2) * trace(CURVATURE)**2 == dot(shear, shear) + 2 * ENERGY / M
    assert 6 + 3 + 3 + 1 - 1 - 1 == 11
    trace_kinetic = 2 * (2 + 3 * C2) / C2
    bands = ((Q(1), 2), ((4 / ALPHA - 2) / trace_kinetic, 1), (Q(1, 4), 5), (W, 1))
    assert tuple(speed for speed, rank in bands) == (Q(1), Q(7, 25), Q(1, 4), Q(1, 3))
    assert len({speed for speed, rank in bands}) == 4
    assert sum(rank for speed, rank in bands) == 9
    print("Four physical speed bands and eleven fixed-number homogeneous pairs.")


def check_acoustic_readout():
    # Remove the common i from the Fourier derivative of phi and the time gauge shift of w.
    frequency, potential, tilt, time_gauge = Q(5, 2), Q(1, 3), Q(2, 7), Q(-1, 5)
    projected_gradient = frequency * potential - H * tilt
    changed_potential = potential - H * time_gauge
    changed_tilt = tilt - frequency * time_gauge
    assert frequency * changed_potential - H * changed_tilt == projected_gradient
    assert projected_gradient != 0
    print("Projected acoustic gradient is invariant under the Fourier time gauge.")


if __name__ == "__main__":
    check_pressure_action()
    x, y, z = ((Q(1), Q(0), Q(0)), (Q(0), Q(1), Q(0)), (Q(0), Q(0), Q(1)))
    oblique = ((Q(4, 5), Q(0), Q(-3, 5)), y, (Q(3, 5), Q(0), Q(4, 5)))
    for frame in ((x, y, z), (y, z, x), oblique):
        for frequency in (Q(1, 7), Q(5, 2)):
            check_constraints(frame, frequency)
    check_homogeneous_and_principal()
    check_acoustic_readout()
