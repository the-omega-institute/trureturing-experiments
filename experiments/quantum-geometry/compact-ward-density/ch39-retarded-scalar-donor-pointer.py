"""Certify the homogeneous causal core of compactly gated donor and pointer waves."""

from fractions import Fraction as F

TERMS = 12


def series_term(coupling, n):
    """The coefficient of t**(4*n) for w'' = coupling * t**2 * w."""
    coefficient = F(1)
    for k in range(1, n + 1):
        coefficient *= coupling / ((4 * k) * (4 * k - 1))
    return coefficient


def component(coupling, branch, parity, derivative=0):
    """Enclose the value or first derivative at t=1 by exact fractions."""
    assert 0 <= coupling <= 1 and branch in (-1, 1)
    assert parity in (0, 1) and derivative in (0, 1)

    def summand(n):
        coefficient = series_term(coupling, n)
        return coefficient * (4 * n) if derivative else coefficient

    def projected_term(n):
        positive = series_term(branch * coupling, n)
        negative = series_term(-branch * coupling, n)
        projection = (positive + (-1)**parity * negative) / 2
        return projection * (4 * n) if derivative else projection

    partial = sum((projected_term(n) for n in range(TERMS + 1)), F(0))
    omitted = TERMS + 1
    # The ratio of successive terms of the full positive series beyond this index
    # is below 1/2, for both the value and the first derivative.
    ratio = coupling / ((4 * omitted + 4) * (4 * omitted + 3))
    if derivative:
        ratio *= F(omitted + 1, omitted)
    assert ratio <= F(1, 2)
    tail = 2 * summand(omitted)
    return (partial - tail, partial) if branch < 0 and parity else (partial, partial + tail)


def negate(interval):
    low, high = interval
    return -high, -low


def interval_product_positive(first, second):
    assert first[0] >= 0 and second[0] >= 0
    return first[0] * second[0], first[1] * second[1]


def check(coupling):
    donor = component(coupling, 1, 0)
    pointer = component(coupling, 1, 1)
    donor_velocity = component(coupling, 1, 0, derivative=1)
    pointer_velocity = component(coupling, 1, 1, derivative=1)
    # The two independently projected branches exchange diagonal waves.
    assert component(coupling, -1, 0) == donor
    assert component(coupling, -1, 1) == negate(pointer)
    assert component(coupling, -1, 0, derivative=1) == donor_velocity
    assert component(coupling, -1, 1, derivative=1) == negate(pointer_velocity)

    eta = coupling / 2
    leading = coupling / 12
    cubic = series_term(coupling, 3)
    remainder = pointer[0] - leading, pointer[1] - leading
    assert remainder[0] >= cubic
    assert remainder[1] <= eta**3 / (1 - eta**2)
    assert pointer[0] >= leading / (1 + eta**2)
    assert donor[0] >= 1 + series_term(coupling, 2)
    if coupling:
        assert remainder[0] > 0 and donor[0] > 1
        assert donor_velocity[0] > 0 and pointer_velocity[0] > 0

    # At the origin grad(C)=grad(P)=0. The field energy rate arising from the
    # switch is -sigma*kappa'(1)*C*P_sigma, the same for both branches.
    product = interval_product_positive(donor, pointer)
    work_rate = negate((2 * coupling * product[0], 2 * coupling * product[1]))
    if coupling:
        assert work_rate[1] < 0
        print(
            f"lambda={str(coupling):>3}  P={float(pointer[0]):.12f}"
            f"  (P-P1)/lambda^3={float(remainder[0]/coupling**3):.12f}"
            f"  dE/dt={float(work_rate[1]):.12f}"
        )
    else:
        assert donor == (1, 1) and pointer == (0, 0) and work_rate == (0, 0)


if __name__ == "__main__":
    check(F(0))
    for strength in (F(1), F(1, 2), F(1, 4), F(1, 8)):
        check(strength)
    print("Exact rational bounds passed for the zero gate and four nonzero gates.")
