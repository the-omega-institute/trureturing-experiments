"""Check the exact planar pure-shape barrier identities."""

from fractions import Fraction as Q


def signed_barrier():
    count = 0
    for scale in (Q(1, 4), Q(2, 3), Q(3)):
        for derivative in (Q(-4), Q(-1, 2), Q(1), Q(9, 7)):
            for curvature in (Q(-3), Q(0), Q(2)):
                for momentum in (Q(-2), Q(0), Q(5, 3)):
                    magnitude = Q(3, 2) * scale * abs(derivative)
                    signed_slope = 3 * scale**2 * (curvature - derivative**2)
                    signed_slope += 2 * momentum * magnitude
                    potential = momentum**2 + scale**2 * (
                        Q(21, 4) * derivative**2 - 3 * curvature
                    )
                    assert potential + signed_slope == (momentum + magnitude)**2
                    count += 1
    return count


def pressure_margin():
    count = 0
    for root in (Q(1), Q(3, 2), Q(2), Q(7, 2), Q(9), Q(99)):
        squared = root**2 - 1/root
        bound = root - 1/(2*root**2)
        assert bound > 0 and bound**2 >= squared
        pressure = 12*root - 3/root**2
        assert pressure - 12*bound == 3/root**2 >= 3/(1 + squared)
        count += 1
    return count


def reflection_slopes():
    count = 0
    for scale in (Q(1, 3), Q(1), Q(7, 2)):
        for curvature in (Q(-2), Q(0), Q(5, 3)):
            left = Q(3, 2) * scale * abs(curvature)
            right = -left
            assert (left > right) == (curvature != 0)
            if curvature == 0:
                assert left == right == 0
                assert 9 - 2*Q(1, 100) - Q(1, 100)**2 > 0
            count += 1
    return count


if __name__ == "__main__":
    print(f"{signed_barrier()} exact signed-slope cancellations passed")
    print(f"{pressure_margin()} exact pressure margins passed")
    print(f"{reflection_slopes()} exact reflection slope checks passed")
