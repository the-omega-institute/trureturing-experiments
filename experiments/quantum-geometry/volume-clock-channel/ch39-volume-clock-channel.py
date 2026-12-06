"""Exact rational checks for the shared-time and conditional channel distances."""

from fractions import Fraction


ZERO = (0, 0)
ONE = (1, 0)
HALF = Fraction(1, 2)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(value, factor):
    return value[0] * factor, value[1] * factor


def conjugate(value):
    return value[0], -value[1]


def multiply(left, right):
    return (left[0] * right[0] - left[1] * right[1],
            left[0] * right[1] + left[1] * right[0])


def squared_modulus(value):
    return value[0] ** 2 + value[1] ** 2


def matrix(size, entry):
    return tuple(tuple(entry(row, column) for column in range(size)) for row in range(size))


def projector(vector):
    # Use explicit rational normalization even for kets with irrational global scale.
    normalization = Fraction(1, sum(map(squared_modulus, vector)))
    return matrix(len(vector), lambda row, column:
                  scale(multiply(vector[row], conjugate(vector[column])), normalization))


def combine(first, second, first_weight=1, second_weight=-1):
    return matrix(len(first), lambda row, column:
                  add(scale(first[row][column], first_weight),
                      scale(second[row][column], second_weight)))


def mask_for_unitary(phases):
    return matrix(4, lambda row, column: multiply(phases[row], conjugate(phases[column])))


def shared_mask(conjugate_phase):
    phase = conjugate(conjugate_phase)
    return mask_for_unitary((ONE, phase, phase, multiply(phase, phase)))


def mask_for_moments(a, b, c):
    return ((ONE, a, a, scale(c, -1)),
            (conjugate(a), ONE, ONE, scale(b, -1)),
            (conjugate(a), ONE, ONE, scale(b, -1)),
            (scale(conjugate(c), -1), scale(conjugate(b), -1),
             scale(conjugate(b), -1), ONE))


def apply_mask(mask, state, reference_size=1):
    return matrix(len(state), lambda row, column:
                  multiply(mask[row // reference_size][column // reference_size],
                           state[row][column]))


def marginal_b(state):
    # Indices are A, B, reference, with the reference changing fastest.
    size = len(state) // 2
    return matrix(size, lambda row, column:
                  add(state[row][column], state[size + row][size + column]))


def half_trace_norm_squared(difference, first, second):
    """Check opposite adjoint blocks of rank at most one and return the exact distance squared."""
    assert all(difference[row][column] == ZERO
               for indices in (first, second) for row in indices for column in indices)
    assert all(difference[col][row] == conjugate(difference[row][col])
               for row in first for col in second)
    block = tuple(tuple(difference[row][col] for col in second) for row in first)
    entries = tuple((r, c) for r in range(len(first)) for c in range(len(second)))
    assert all(multiply(block[r][c], block[s][t]) == multiply(block[r][t], block[s][c])
               for r, c in entries for s, t in entries)
    # The only possible nonzero singular value of the cross block is its Frobenius norm.
    return sum(squared_modulus(block[r][c]) for r, c in entries)


def check_shared_distance(mask, shared, z):
    difference = combine(mask, shared)
    assert tuple(tuple(difference[r][c] for c in (1, 2)) for r in (0, 3)) == (
        (scale(z, HALF),) * 2, (scale(conjugate(z), -HALF),) * 2)
    product_probe = projector((ONE,) * 4)
    assert half_trace_norm_squared(apply_mask(difference, product_probe), (0, 3), (1, 2)) == Fraction(4, 25)

    # The reference records two distinct superpositions of the joint energy states.
    reference_probe = projector((ONE, ZERO, ZERO, ONE, ONE, ZERO, ZERO, ONE))
    assert half_trace_norm_squared(apply_mask(difference, reference_probe, 2),
                                   (0, 1, 6, 7), (2, 3, 4, 5)) == Fraction(4, 25)
    print("Product and entangled-reference probes attain half-diamond distance 2/5.")


def check_conditional_distance(mask):
    energy_zero = projector((ONE, ONE, ZERO, ZERO))
    energy_one = projector((ZERO, ZERO, ONE, ONE))
    difference = marginal_b(apply_mask(mask, combine(energy_zero, energy_one)))
    assert half_trace_norm_squared(difference, (0,), (1,)) == Fraction(16, 25)

    # A has a definite energy and B is in a Bell state with the reference.
    energy_zero_bell = projector((ONE, ZERO, ZERO, ONE, ZERO, ZERO, ZERO, ZERO))
    energy_one_bell = projector((ZERO, ZERO, ZERO, ZERO, ONE, ZERO, ZERO, ONE))
    difference = marginal_b(apply_mask(mask, combine(energy_zero_bell, energy_one_bell), 2))
    assert half_trace_norm_squared(difference, (0, 1), (2, 3)) == Fraction(16, 25)

    minus = scale(ONE, -1)
    energy_zero_minus = projector((ONE, minus, ZERO, ZERO))
    energy_one_minus = projector((ZERO, ZERO, ONE, minus))
    correlated = combine(energy_zero, energy_one_minus, HALF, HALF)
    anticorrelated = combine(energy_zero_minus, energy_one, HALF, HALF)
    assert marginal_b(correlated) == marginal_b(anticorrelated)
    assert marginal_b(correlated) == ((scale(ONE, HALF), ZERO), (ZERO, scale(ONE, HALF)))
    difference = marginal_b(apply_mask(mask, combine(correlated, anticorrelated)))
    assert half_trace_norm_squared(difference, (0,), (1,)) == Fraction(16, 25)
    print("Energy labels and correlated inputs attain conditional trace distance 4/5.")


def check_nonzero_offset():
    y = (Fraction(7, 25), Fraction(24, 25))
    assert squared_modulus(y) == 1
    a, b = multiply(y, y), y
    c = multiply(a, y)
    mask = mask_for_unitary((ONE, conjugate(a), conjugate(a), scale(conjugate(c), -1)))
    assert mask == mask_for_moments(a, b, c)
    z = add(a, b)
    assert squared_modulus(z) == Fraction(64, 25)

    a_prime = scale(add(a, scale(b, -1)), HALF)
    phase = scale(a_prime, Fraction(5, 3))
    assert squared_modulus(phase) == 1
    assert multiply(phase, phase) == scale(c, -1)
    shared = combine(shared_mask(phase), shared_mask(scale(phase, -1)),
                     Fraction(4, 5), Fraction(1, 5))
    assert shared == mask_for_moments(a_prime, scale(a_prime, -1), c)
    check_shared_distance(mask, shared, z)
    check_conditional_distance(mask)


def check_zero_offset_sum():
    # Equal probability at X=±pi/6 gives a=cos(2pi/3), b=cos(pi/3), c=cos(pi).
    a, b, c = scale(ONE, -HALF), scale(ONE, HALF), scale(ONE, -1)
    actual = mask_for_moments(a, b, c)
    shared = combine(shared_mask(ONE), shared_mask(scale(ONE, -1)), Fraction(1, 4), Fraction(3, 4))
    assert actual == shared
    assert actual[0][1] == actual[2][3]
    assert actual[0][2] == actual[1][3]
    print("Offsets ±π/6 give exact channel equality and zero conditional distance.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_nonzero_offset()
    check_zero_offset_sum()
