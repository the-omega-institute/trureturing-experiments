"""Exact rational checks for the jitter density matrices and Gaussian root."""

from fractions import Fraction


BASIS = range(4)
ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))
V_ZERO = (1, 0, 0, -1)
V_PLUS = (1, 0, 0, 1)
V_SYMMETRIC = (0, 1, 1, 0)
V_ANTISYMMETRIC = (0, 1, -1, 0)


def add(first, second):
    return first[0] + second[0], first[1] + second[1]


def scale(number, factor):
    return number[0] * factor, number[1] * factor


def conjugate(number):
    return number[0], -number[1]


def multiply(first, second):
    return first[0] * second[0] - first[1] * second[1], first[0] * second[1] + first[1] * second[0]


def average(weighted_numbers):
    total = ZERO
    for weight, number in weighted_numbers:
        total = add(total, scale(number, weight))
    return total


def phase_moments(phases):
    """Return a=E[Y²], b=E[Y], c=E[Y³] for unit Y=e^(2iX)."""
    assert sum(weight for weight, _ in phases) == 1
    assert all(multiply(phase, conjugate(phase)) == ONE for _, phase in phases)
    squares = tuple(multiply(phase, phase) for _, phase in phases)
    a = average((weight, square) for (weight, _), square in zip(phases, squares, strict=True))
    b = average(phases)
    c = average((weight, multiply(square, phase))
                for (weight, phase), square in zip(phases, squares, strict=True))
    return a, b, c


def density(a, b, c):
    """Return 4ρ in the ordered joint energy basis."""
    return (
        (ONE, a, a, scale(c, -1)),
        (conjugate(a), ONE, ONE, scale(b, -1)),
        (conjugate(a), ONE, ONE, scale(b, -1)),
        (scale(conjugate(c), -1), scale(conjugate(b), -1), scale(conjugate(b), -1), ONE),
    )


def partial_transpose(matrix):
    return tuple(tuple(matrix[(row & 2) | (column & 1)][(column & 2) | (row & 1)]
                       for column in BASIS) for row in BASIS)


def matrix_in_basis(matrix, vectors):
    # Each supplied sign vector has norm sqrt(2).
    return tuple(tuple(average(
        (Fraction(left[row] * right[column], 2), matrix[row][column])
        for row in BASIS for column in BASIS
    ) for right in vectors) for left in vectors)


def check_block_identity(a, b, c):
    assert a[1] == 0 and add(a, b) == ZERO
    original = density(a, b, c)
    transformed = matrix_in_basis(
        partial_transpose(original), (V_ZERO, V_PLUS, V_SYMMETRIC, V_ANTISYMMETRIC)
    )
    assert transformed[0] == (ZERO,) * 4
    remaining = tuple(row[1:] for row in transformed[1:])
    signs = (1, 1, 1, -1)
    sign_removed = tuple(tuple(scale(original[row][column], signs[row] * signs[column])
                               for column in BASIS) for row in BASIS)
    assert remaining == matrix_in_basis(sign_removed, (V_SYMMETRIC, V_ZERO, V_PLUS))
    assert remaining[1][2] == (0, c[1])
    assert remaining[2][1] == (0, -c[1])


def check_discrete_offsets():
    # For X=±pi/6 equally likely, the three expectations are cos(2pi/3),
    # cos(pi/3), and cos(pi), respectively.
    a, b, c = (Fraction(-1, 2), 0), (Fraction(1, 2), 0), (-1, 0)
    check_block_identity(a, b, c)
    shared_products = ((Fraction(1, 4), (1, 1, 1, 1)), (Fraction(3, 4), (1, -1, -1, 1)))
    product_mixture = tuple(tuple(
        (sum(weight * state[row] * state[column] for weight, state in shared_products), 0)
        for column in BASIS) for row in BASIS)
    assert density(a, b, c) == product_mixture
    print("Offsets ±pi/6 reproduce the exact shared-time mixture with weights 1/4 and 3/4.")

    phases = (
        (Fraction(25, 117), (Fraction(3, 5), Fraction(4, 5))),
        (Fraction(25, 117), (Fraction(-3, 5), Fraction(4, 5))),
        (Fraction(40, 117), (0, -1)),
        (Fraction(27, 117), ONE),
    )
    a, b, c = phase_moments(phases)
    assert (a, b, c) == ((Fraction(-3, 13), 0), (Fraction(3, 13), 0),
                         (Fraction(3, 13), Fraction(32, 65)))
    check_block_identity(a, b, c)
    print("The positive block agrees with the original conjugated density at complex c.")

    # For deterministic Y=i, the null quadratic form couples to other rows
    # through a+b=-1+i.
    a, b, c = phase_moments(((Fraction(1), (0, 1)),))
    matrix = partial_transpose(density(a, b, c))
    image = tuple(add(row[0], scale(row[3], -1)) for row in matrix)
    assert image == (ZERO, add(a, b), conjugate(add(a, b)), ZERO)
    assert image[1] == (-1, 1)


def check_shared_time_distance():
    # A nonreal offset moment tests both conjugated matrix entries.
    a, b, c = phase_moments(((Fraction(1), (Fraction(3, 5), Fraction(4, 5))),))
    state = density(a, b, c)
    closest = density(scale(add(a, scale(b, -1)), Fraction(1, 2)),
                      scale(add(b, scale(a, -1)), Fraction(1, 2)), c)
    assert closest == tuple(tuple(scale(add(state[row][col],
        conjugate(state[3 - row][3 - col])), Fraction(1, 2))
        for col in BASIS) for row in BASIS)
    delta = tuple(tuple(add(state[row][col], scale(closest[row][col], -1))
                        for col in BASIS) for row in BASIS)
    z = add(a, b)
    assert multiply(z, conjugate(z)) == (Fraction(16, 5), 0)
    expected = density(scale(z, Fraction(1, 2)), scale(z, Fraction(1, 2)), ZERO)
    assert all(delta[row][col] == (ZERO if row == col or {row, col} == {1, 2}
                                  else expected[row][col])
               for row in BASIS for col in BASIS)
    assert average((1, multiply(delta[row][col], delta[col][row]))
                   for row in BASIS for col in BASIS) == (Fraction(32, 5), 0)
    print("The calibrated shared-time distance is exactly 1/sqrt(5) for Y=(3+4i)/5.")


def gaussian_root_bracket(t):
    a, b, c = t ** 4, t, t ** 9
    coupling, difference = a + b, a - b

    def polynomial(x):
        return x * ((1 - c + x) * (2 + x) - difference ** 2) - coupling ** 2 * (2 + x)

    lower, upper = Fraction(0), Fraction(4)
    assert polynomial(lower) < 0 < polynomial(upper)
    for _ in range(96):
        midpoint = (lower + upper) / 2
        value = polynomial(midpoint)
        if value == 0:
            return midpoint, midpoint
        if value < 0:
            lower = midpoint
        else:
            upper = midpoint
    return lower, upper


def check_gaussian():
    assert gaussian_root_bracket(Fraction(1)) == (2, 2)
    for t in (Fraction(1), Fraction(1, 2), Fraction(1, 10), Fraction(1, 1000)):
        lower, upper = gaussian_root_bracket(t)
        assert 0 < lower <= upper
        lower_ratio, upper_ratio = lower / t ** 2, upper / t ** 2
        if t == Fraction(1, 1000):
            assert Fraction(999, 1000) < lower_ratio <= upper_ratio < Fraction(1001, 1000)
        print(f"Gaussian t={t}, negativity={float((lower + upper) / 8):.12g}, "
              f"ratio to t^2/4={float((lower_ratio + upper_ratio) / 2):.12g}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_discrete_offsets()
    check_shared_time_distance()
    check_gaussian()
