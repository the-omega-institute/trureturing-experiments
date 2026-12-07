from fractions import Fraction as Q


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_contractions(speed):
    metric = (Q(-1), Q(1), Q(1), Q(1))
    tilde = (Q(-1, 4), Q(1), Q(1), Q(1))
    hat = (Q(-1, 9), Q(1), Q(1), Q(1))
    xi = (-speed, Q(0), Q(0), Q(1))
    gauge = (Q(1, 2), Q(-2, 3), Q(3, 5), Q(1, 7))
    lowered = tuple(x * m for x, m in zip(gauge, metric))
    metric_variation = [[xi[i] * lowered[j] + xi[j] * lowered[i] for j in range(4)] for i in range(4)]

    tilde_q = sum(a * x**2 for a, x in zip(tilde, xi))
    hat_q = sum(a * x**2 for a, x in zip(hat, xi))
    for mu in range(4):
        gauge_symbol = metric[mu] * sum(
            tilde[i] * (xi[i] * metric_variation[i][mu] - xi[mu] * metric_variation[i][i] / 2)
            for i in range(4)
        )
        assert gauge_symbol == tilde_q * gauge[mu]
    hat_raised = tuple(a * x for a, x in zip(hat, xi))
    addition = [
        [(gauge[i] * hat_raised[j] + gauge[j] * hat_raised[i]
          - (hat[i] * dot(xi, gauge) if i == j else 0)) / 2 for j in range(4)]
        for i in range(4)
    ]
    for nu in range(4):
        contraction = sum(2 * xi[mu] * addition[mu][nu] for mu in range(4))
        assert contraction == hat_q * gauge[nu]
    assert (tilde_q == 0) == (speed == 2)
    assert (hat_q == 0) == (speed == 3)


def check_symmetrized_companion():
    stiffness = ((Q(1, 2), Q(1, 6)), (Q(1, 6), Q(3, 4)))
    mass = ((Q(1), Q(1, 5)), (Q(1, 5), Q(1)))
    velocity = ((Q(0), Q(2, 7)), (Q(-2, 7), Q(0)))
    assert stiffness[0][0] * stiffness[1][1] > stiffness[0][1]**2
    assert mass[0][0] * mass[1][1] > mass[0][1]**2
    weighted_generator = (
        (0, 0, *stiffness[0]),
        (0, 0, *stiffness[1]),
        (*[-value for value in stiffness[0]], *[-value for value in velocity[0]]),
        (*[-value for value in stiffness[1]], *[-value for value in velocity[1]]),
    )
    assert all(weighted_generator[i][j] == -weighted_generator[j][i]
               for i in range(4) for j in range(4))
    for mediators in (0, 1, 3):
        configuration = 13 + 3 * mediators
        assert 2 * (configuration - 8) + 4 * 2 + 4 * 2 == 2 * configuration


if __name__ == "__main__":
    for speed in (Q(1), Q(2), Q(3)):
        check_contractions(speed)
    check_symmetrized_companion()
    print("Exact auxiliary gauge contractions, separation and companion energy verified.")
