"""Certify the four intervals for the optimal four-copy success coefficient."""

from fractions import Fraction as Q

from check_blocks import check_blocks


def bernstein(values):
    """Cubic Bernstein coefficients from values at 0, 1/3, 2/3 and 1."""
    left, first, second, right = values
    first_sum = (27 * first - 8 * left - right) / 6
    second_sum = (27 * second - left - 8 * right) / 6
    return (left, (2 * first_sum - second_sum) / 3,
            (2 * second_sum - first_sum) / 3, right)


def check_optimum():
    # Each candidate returns a numerator for a, a common denominator, and
    # the numerator for the upper bound on the norm. All have degree <= 2.
    pieces = [
        (Q(0), Q(6, 41), lambda u: (12, 19, 40), (0, 1)),
        (Q(6, 41), Q(6, 35), lambda u: (48 - 280*u, 6 + 35*u, 160*u), (1, 2)),
        (Q(6, 35), Q(1, 2), lambda u: (0, 3, 40*u), (2,)),
        (Q(1, 2), Q(1), lambda u: (0, 3, 80*u*u), (3,)),
    ]
    previous = None
    for left, right, candidate, active in pieces:
        certificates = []
        for i in range(4):
            u = left + (right - left) * i / 3
            a, denominator, norm = map(Q, candidate(u))
            # Clear the common positive denominator. Each gap has degree <= 3.
            gaps = [norm - 10*a/3, norm - (16*denominator - 2*a)/7,
                    norm - 5*u*(a + 8*denominator)/3, norm - 80*u*u*denominator/3]
            certificates.append([denominator, a, 8*denominator - a] + gaps)
        coefficients = list(map(bernstein, zip(*certificates)))
        assert min(coefficients[0]) > 0
        assert all(min(values) >= 0 for values in coefficients[1:])
        assert all(coefficients[3 + j] == (0, 0, 0, 0) for j in active)
        # The first two pieces balance an increasing and a decreasing affine
        # branch. The third minimizes an increasing branch at a=0. The last
        # meets the bound independent of a.
        if active == (2,):
            assert coefficients[1] == (0, 0, 0, 0)
        _, dl, nl = candidate(left)
        _, dr, nr = candidate(right)
        if previous is not None:
            assert previous == (left, Q(dl, nl))
        previous = right, Q(dr, nr)
        print(f"u in [{left}, {right}]: all Bernstein bounds and active branches verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_blocks()
    check_optimum()
