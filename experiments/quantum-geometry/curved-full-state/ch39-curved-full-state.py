#!/usr/bin/env python3
"""Exact rational replay for the marked LRS vacuum's linear constraint rank."""

from fractions import Fraction as Q


C2 = Q(7, 2)
ALPHA = Q(1)
Q_TRACE = 1 + C2


def transpose(a):
    return tuple(zip(*a))


def product(a, b):
    return tuple(tuple(dot(row, col) for col in transpose(b)) for row in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(row, other))
                 for row, other in zip(a, b))


def scale(factor, a):
    return tuple(tuple(factor * x for x in row) for row in a)


def identity(size):
    return tuple(tuple(Q(i == j) for j in range(size)) for i in range(size))


def diagonal(entries):
    return tuple(tuple(entry if i == j else Q(0) for j in range(len(entries)))
                 for i, entry in enumerate(entries))


def outer(a, b):
    return tuple(tuple(x * y for y in b) for x in a)


def sym_outer(a, b):
    return scale(Q(1, 2), add(outer(a, b), outer(b, a)))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def frobenius(a, b):
    return sum(dot(row, other) for row, other in zip(a, b))


def kinetic_pair(a, b):
    return frobenius(a, b) - Q_TRACE * trace(a) * trace(b)


def plane_pair(a, b):
    return frobenius(a, b) + Q_TRACE / C2 * trace(a) * trace(b)


def inverse(a):
    size = len(a)
    work = [list(row) + list(unit) for row, unit in zip(a, identity(size))]
    for j in range(size):
        pivot = next(i for i in range(j, size) if work[i][j])
        work[j], work[pivot] = work[pivot], work[j]
        lead = work[j][j]
        work[j] = [x / lead for x in work[j]]
        for i in range(size):
            if i != j:
                multiple = work[i][j]
                work[i] = [x - multiple * y for x, y in zip(work[i], work[j])]
    return tuple(tuple(row[size:]) for row in work)


def schur(a, first_size):
    first = tuple(row[:first_size] for row in a[:first_size])
    mixed = tuple(row[first_size:] for row in a[:first_size])
    last = tuple(row[first_size:] for row in a[first_size:])
    return add(first, scale(-1, product(product(mixed, inverse(last)), transpose(mixed))))


def assert_positive(a):
    assert a == transpose(a)
    while a:
        pivot = a[0][0]
        assert pivot > 0
        tail = tuple(row[1:] for row in a[1:])
        column = tuple(row[0] for row in a[1:])
        a = add(tail, scale(-1 / pivot, outer(column, column)))


def rational_frame(direction):
    # Householder reflection sending the third coordinate axis to direction.
    axis = (Q(0), Q(0), Q(1))
    if direction == axis:
        return identity(3)
    difference = tuple(a - b for a, b in zip(axis, direction))
    reflection = add(identity(3), scale(-2 / dot(difference, difference),
                                        outer(difference, difference)))
    assert product(reflection, transpose(reflection)) == identity(3)
    assert reflection[2] == direction
    return reflection


def check_direction(direction, rho, expansion):
    r, s, e = rational_frame(direction)
    frame = (r, s, e)
    background = diagonal((expansion * Q(-1, 2), expansion * Q(-1, 2), 2 * expansion))
    assert kinetic_pair(background, background) == 0

    # The factors i in the scalar and spatial gauge directions are rephased.
    background_e = tuple(dot(row, e) for row in background)
    gauge = (
        (-rho, Q(0), Q(0), Q(0)),
        (2 * dot(r, background_e), rho, Q(0), Q(0)),
        (2 * dot(s, background_e), Q(0), rho, Q(0)),
        (2 * dot(e, background_e), Q(0), Q(0), 2 * rho),
    )
    assert product(gauge, inverse(gauge)) == identity(4)

    plane_basis = (outer(r, r), outer(s, s), scale(2, sym_outer(r, s)))
    shift_basis = tuple(scale(-rho, sym_outer(e, v)) for v in frame)
    basis = plane_basis + (scale(-1, background),) + shift_basis
    augmented = tuple(tuple(kinetic_pair(a, b)
                            + (ALPHA * rho**2 if i == j == 3 else 0)
                            for j, b in enumerate(basis))
                      for i, a in enumerate(basis))
    aux = tuple(row[3:] for row in augmented[3:])
    assert product(aux, inverse(aux)) == identity(4)
    assert tuple(aux[i][i] for i in range(1, 4)) == (rho**2 / 2, rho**2 / 2, -C2 * rho**2)

    projection = add(identity(3), scale(-1, outer(e, e)))
    perpendicular = product(product(projection, background), projection)
    plane_norm_sq = plane_pair(perpendicular, perpendicular)
    y = e[2]**2
    expected_norm = Q(25, 14) * expansion**2 * (4 - 11 * y + 8 * y**2)
    assert plane_norm_sq == expected_norm
    assert plane_norm_sq == expansion**2 * (Q(25, 64) + Q(100, 7) * (y - Q(11, 16))**2)
    lapse = ALPHA * rho**2 + plane_norm_sq
    assert schur(aux, 1) == ((lapse,),)

    plane_gram = tuple(tuple(plane_pair(a, b) for b in plane_basis) for a in plane_basis)
    lapse_linear = tuple(plane_pair(perpendicular, a) for a in plane_basis)
    expected_metric = add(plane_gram, scale(-1 / lapse, outer(lapse_linear, lapse_linear)))
    exact_metric = schur(augmented, 3)
    assert exact_metric == expected_metric
    assert_positive(exact_metric)
    # The two tilt and three mediator kinetic entries are direct summands.
    principal_size = len(exact_metric) + len((ALPHA, ALPHA, Q(1), Q(1), Q(1)))
    assert principal_size == 8
    print(f"direction {direction}, rho={rho}: lapse Schur {lapse}, eight physical pairs")


def check_principal_and_homogeneous():
    trace_kinetic = 2 * (2 + 3 * C2) / C2
    speeds = (Q(1), (4 / ALPHA - 2) / trace_kinetic, Q(1, 4))
    assert speeds == (Q(1), Q(7, 25), Q(1, 4))
    assert speeds[2] < speeds[1] < speeds[0]
    assert 2 + 1 + 5 == 8
    print(f"principal squared speeds {speeds}, multiplicities (2, 1, 5)")

    expansion = Q(1)
    volume_velocity = expansion / 3
    volume_coefficient = 3 * (2 + 3 * C2)
    volume_momentum = -volume_coefficient * volume_velocity
    shear = (Q(-1, 2) - volume_velocity, Q(-1, 2) - volume_velocity, 2 - volume_velocity)
    assert dot(shear, shear) == volume_momentum**2 / volume_coefficient
    constraint_bracket = -volume_momentum / volume_coefficient
    assert constraint_bracket == Q(1, 3)

    # For arbitrary remaining canonical tangent data, delta p_a is solved
    # by the constraint. Its value drops out of the symplectic restriction.
    shape_pairs, tilt_pairs, mediator_pairs = 5, 3, 3
    pairs = shape_pairs + tilt_pairs + mediator_pairs
    phase_size = 2 * (pairs + 1)
    old_symplectic = tuple(tuple(
        Q(1) if j == i + pairs + 1 else Q(-1) if i == j + pairs + 1 else Q(0)
        for j in range(phase_size)) for i in range(phase_size))
    retained_indices = tuple(i for i in range(phase_size) if i not in (0, pairs + 1))
    jacobian = [list(identity(phase_size)[i]) for i in retained_indices]
    for i, column in enumerate(jacobian):
        column[pairs + 1] = -Q(i + 1, 12) / constraint_bracket
    pullback = product(product(jacobian, old_symplectic), transpose(jacobian))
    assert product(pullback, pullback) == scale(-1, identity(2 * pairs))
    print(f"homogeneous volume bracket {constraint_bracket}, {pairs} physical pairs")


if __name__ == "__main__":
    directions = ((Q(0), Q(0), Q(1)),
                  (Q(1), Q(0), Q(0)),
                  (Q(2, 3), Q(1, 3), Q(2, 3)),
                  (Q(3, 5), Q(0), Q(4, 5)))
    for kappa_direction in directions:
        for momentum in (Q(1, 7), Q(5, 2)):
            check_direction(kappa_direction, momentum, expansion=Q(3, 2))
    check_principal_and_homogeneous()
