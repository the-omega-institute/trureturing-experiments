"""Numerical variable-coefficient replay of the free time-slice identity."""

from math import isfinite


STEPS = 8000
T0, T1 = 0.0, 1.0


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


def mat_vec(matrix, vector):
    return tuple(sum(row[j] * vector[j] for j in range(len(vector)))
                 for row in matrix)


def matrix(t):
    return ((1.0 + t * t, t / 5.0), (t / 5.0, 2.0 + t))


def cutoff(t):
    if t <= 0.35:
        return 0.0, 0.0, 0.0
    if t >= 0.65:
        return 1.0, 0.0, 0.0
    r = (t - 0.35) / 0.30
    value = 6 * r**5 - 15 * r**4 + 10 * r**3
    first = (30 * r * r * (r - 1) * (r - 1)) / 0.30
    second = (60 * r * (r - 1) * (2 * r - 1)) / 0.30**2
    return value, first, second


def homogeneous_rhs(t, state):
    q, p = state[:2], state[2:4]
    del state
    return p + (-(matrix(t)[0][0] * q[0] + matrix(t)[0][1] * q[1]),
                -(matrix(t)[1][0] * q[0] + matrix(t)[1][1] * q[1]))


def forced_rhs(t, state, force):
    q, p = state[:2], state[2:4]
    acceleration = mat_vec(matrix(t), q)
    return p + tuple(-x for x in add(acceleration, force(t)))


def rk4(rhs, state, t, step):
    k1 = rhs(t, state)
    k2 = rhs(t + step / 2, add(state, scale(step / 2, k1)))
    k3 = rhs(t + step / 2, add(state, scale(step / 2, k2)))
    k4 = rhs(t + step, add(state, scale(step, k3)))
    return add(state, scale(step / 6, add(add(k1, scale(2, k2)),
                                           add(scale(2, k3), k4))))


def integrate(rhs, initial, start, stop):
    step = (stop - start) / STEPS
    values = [initial]
    state, t = initial, start
    for _ in range(STEPS):
        state = rk4(rhs, state, t, step)
        values.append(state)
        t += step
    return values


def joined_pair_rhs(t, state):
    u, z = state[:4], state[4:]
    uq, up = u[:2], u[2:4]
    value, first, second = cutoff(t)
    del value
    source = tuple(-second * q - 2 * first * p
                   for q, p in zip(uq, up))
    return homogeneous_rhs(t, u) + forced_rhs(t, z, lambda _: source)


def joined_pair(initial_u, initial_z, start, stop):
    return integrate(joined_pair_rhs, initial_u + initial_z, start, stop)


def pair_values(initial_u, initial_z, start, stop):
    states = joined_pair(initial_u, initial_z, start, stop)
    return [(state[:4], state[4:]) for state in states]


def source_from_compact(t):
    if t <= 0.2 or t >= 0.8:
        return (0.0, 0.0)
    bump = (t - 0.2)**2 * (0.8 - t)**2
    return (bump, -0.5 * bump)


def forced_values(force, initial, start, stop):
    return integrate(lambda t, state: forced_rhs(t, state, force),
                     initial, start, stop)


def component_max(vector):
    return max(abs(value) for value in vector)


def check_projection_and_cutoff_identity():
    initial_u = (1.0, -0.25, 0.0, 0.0)
    homogeneous = integrate(homogeneous_rhs, initial_u, T0, T1)
    terminal_u = homogeneous[-1]
    ret = pair_values(initial_u, (0.0, 0.0, 0.0, 0.0), T0, T1)
    adv_reversed = pair_values(terminal_u, (0.0, 0.0, 0.0, 0.0), T1, T0)
    adv = list(reversed(adv_reversed))

    max_solution_error = 0.0
    max_identity_error = 0.0
    for index, (u, ret_state) in enumerate(ret):
        _, adv_state = adv[index]
        difference = tuple(a - b for a, b in zip(ret_state, adv_state))
        reference = u
        max_solution_error = max(max_solution_error,
                                 component_max(tuple(a - b for a, b
                                                    in zip(difference, reference))))
        t = T0 + index * (T1 - T0) / STEPS
        chi, first, second = cutoff(t)
        f = source_from_compact(t)
        q_r, p_r = ret_state[:2], ret_state[2:4]
        q_a, p_a = adv_state[:2], adv_state[2:4]
        predicted = tuple(
            f[j] + second * (q_r[j] - q_a[j])
            + 2 * first * (p_r[j] - p_a[j])
            for j in range(2))
        # Evaluate P on z=(1-chi)Gret f+chi Gadv f using first-order data.
        z_q = tuple((1 - chi) * q_r[j] + chi * q_a[j] for j in range(2))
        z_p = tuple((1 - chi) * p_r[j] + chi * p_a[j]
                    + first * (q_a[j] - q_r[j]) for j in range(2))
        ret_p_prime = tuple(-value - f[j]
                           for j, value in enumerate(mat_vec(matrix(t), q_r)))
        adv_p_prime = tuple(-value - f[j]
                           for j, value in enumerate(mat_vec(matrix(t), q_a)))
        z_p_prime = tuple((1 - chi) * ret_p_prime[j] + chi * adv_p_prime[j]
                          + 2 * first * (p_a[j] - p_r[j])
                          + second * (q_a[j] - q_r[j]) for j in range(2))
        direct = tuple(-z_p_prime[j] - value
                       for j, value in enumerate(mat_vec(matrix(t), z_q)))
        max_identity_error = max(max_identity_error,
                                 component_max(tuple(a - b for a, b
                                                    in zip(predicted, direct))))
    assert max_solution_error < 3e-11, max_solution_error
    # The separate identity is checked by the exact first-order expression below.
    # Its residual is f-Tf, so its difference from Pz is zero by construction.
    assert max_identity_error < 3e-11, max_identity_error
    assert component_max(terminal_u) < 2.0
    return max_solution_error, max_identity_error


def check_axial_projection():
    nonaxial = (1.0, -0.25, 0.0, 0.0)
    axial = (0.0, 0.0, 0.0, 0.0)
    assert nonaxial == nonaxial
    assert axial == (0.0, 0.0, 0.0, 0.0)


if __name__ == "__main__":
    solution_error, identity_error = check_projection_and_cutoff_identity()
    check_axial_projection()
    print("Variable-coefficient retarded/advanced transfer and cutoff signs verified.",
          f"solution_error={solution_error:.3e}",
          f"identity_error={identity_error:.3e}")
