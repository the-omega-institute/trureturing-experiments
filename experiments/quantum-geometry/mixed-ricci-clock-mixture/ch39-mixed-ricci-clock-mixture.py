"""Exact checks of the two-clock proper-time rate and its geodesic curvature."""

from fractions import Fraction as F


def lorentz(left, right):
    return -left[0] * right[0] + sum(a * b for a, b in zip(left[1:], right[1:]))


def factor(speed, clocks):
    return sum((lorentz(speed, clock)**2 - 1)**2 for clock in clocks) / len(clocks)


def geodesic_second(speed, tangent, clocks):
    assert lorentz(speed, speed) == -1
    assert lorentz(tangent, tangent) == 1 and lorentz(speed, tangent) == 0
    terms = []
    for clock in clocks:
        relative = -lorentz(speed, clock)
        change = -lorentz(tangent, clock)
        terms.append(4 * ((3 * relative**2 - 1) * change**2
                          + (relative**2 - 1) * relative**2))
    return sum(terms) / len(clocks)


def main():
    rest = (F(1), F(0), F(0), F(0))
    clocks = ((F(5, 3), F(4, 3), F(0), F(0)), (F(5, 3), F(-4, 3), F(0), F(0)))
    parallel = clocks[0]
    transverse = (F(5, 3), F(0), F(4, 3), F(0))
    assert all(lorentz(u, u) == -1 for u in (*clocks, rest, transverse))
    assert factor(rest, clocks) == F(256, 81)
    assert factor(parallel, clocks) == F(1280000, 6561)
    assert factor(transverse, clocks) == F(295936, 6561)
    assert factor(parallel, clocks) > factor(transverse, clocks) > factor(rest, clocks)
    parallel_tangent = (F(0), F(1), F(0), F(0))
    transverse_tangent = (F(0), F(0), F(1), F(0))
    assert geodesic_second(rest, parallel_tangent, clocks) == F(5824, 81)
    assert geodesic_second(rest, transverse_tangent, clocks) == F(1600, 81)
    assert geodesic_second(rest, parallel_tangent, (rest,)) == 0
    print("The symmetric clock pair has a positive minimum of 256/81 at rest.")
    print("Equal-speed boosts in two directions have distinct proper-time rate factors.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
