from fractions import Fraction as Q


def ordered_coupling(left, right):
    assert sum(weight for _, weight in left) == sum(weight for _, weight in right)
    left = iter(left)
    right = iter(right)
    x, x_mass = next(left, (None, 0))
    y, y_mass = next(right, (None, 0))
    pairs = []
    while x_mass and y_mass:
        shipped = min(x_mass, y_mass)
        pairs.append((x, y, shipped))
        x_mass -= shipped
        y_mass -= shipped
        if x_mass == 0:
            x, x_mass = next(left, (None, 0))
        if y_mass == 0:
            y, y_mass = next(right, (None, 0))
    assert x_mass == y_mass == 0
    return pairs


def parameters(first_momentum, second_momentum, x, y):
    separation = second_momentum - first_momentum
    speed_squared = (y - x) / separation
    mass_squared = x - first_momentum * speed_squared
    return mass_squared, speed_squared


def check_budget():
    first_momentum, second_momentum = Q(1), Q(3)
    left = [(Q(2), Q(3, 16)), (Q(9, 4), Q(3, 16))]
    right = [(Q(5, 2), Q(3, 16)), (Q(11, 4), Q(3, 16))]
    ordered = ordered_coupling(left, right)
    crossed = [(left[0][0], right[1][0], Q(3, 16)), (left[1][0], right[0][0], Q(3, 16))]
    totals = []
    for transport in (ordered, crossed):
        cost = Q(0)
        for x, y, weight in transport:
            mass, speed = parameters(first_momentum, second_momentum, x, y)
            assert mass > 0 and 0 < speed < 1
            assert mass + speed * first_momentum == x and mass + speed * second_momentum == y
            cost += weight / (1 - speed)
        totals.append(cost)
    assert totals == [Q(1, 2), Q(18, 35)]
    assert totals[0] < totals[1]
    # Scaling these marginals by 16/15 preserves raw mass under half but exceeds the budget.
    assert Q(16, 15) * Q(3, 8) < Q(1, 2) < Q(16, 15) * totals[0]


def check_boundaries():
    assert parameters(Q(1), Q(3), Q(2), Q(2)) == (Q(2), Q(0))
    assert parameters(Q(1), Q(3), Q(2), Q(4)) == (Q(1), Q(1))
    assert parameters(Q(1), Q(3), Q(1, 8), Q(3, 8)) == (Q(0), Q(1, 8))
    left = [(Q(2), Q(1, 8)), (Q(9, 4), Q(1, 4))]
    right = [(Q(5, 2), Q(1, 4)), (Q(11, 4), Q(1, 8))]
    pairs = ordered_coupling(left, right)
    assert pairs == [(Q(2), Q(5, 2), Q(1, 8)),
                     (Q(9, 4), Q(5, 2), Q(1, 8)),
                     (Q(9, 4), Q(11, 4), Q(1, 8))]


if __name__ == "__main__":
    check_budget()
    check_boundaries()
    print("Exact common mediator, crossed budget and open boundary fixtures verified.")
