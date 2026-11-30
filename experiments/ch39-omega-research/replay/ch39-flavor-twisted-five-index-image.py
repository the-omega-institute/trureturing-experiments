"""Exact Chern-character and integer-lattice replay for the two flavor twists."""

from itertools import combinations

import sympy as sp


RANKS = (6, 2, 3, 3, 1)
FIRST_CHERN_COEFFICIENTS = (1, -1, -2, 1, 1)
HYPERCHARGES = (1, -3, -4, 2, 6)


def indices(a, t, h, b, c, epsilon):
    return (
        3 * a - 2 * b - 3 * c + 6 * t + h,
        a - c + 2 * t - h,
        2 * a - b + 3 * t - 2 * epsilon * h,
        a - b + 3 * t + epsilon * h,
        a + t + epsilon * h,
    )


def weighted(values):
    return sp.expand(sum(charge * value for charge, value in zip(HYPERCHARGES, values)))


def singlet_residual(values):
    _, _, up, down, electron = values
    return sp.expand(electron - up + down)


def recover(values, epsilon):
    _, lepton, up, down, electron = values
    h = weighted(values) / (4 + 16 * epsilon)
    t = singlet_residual(values) - 4 * epsilon * h
    a = electron - t - epsilon * h
    b = a + 3 * t + epsilon * h - down
    c = a + 2 * t - h - lepton
    assert sp.expand(a - (up - down + 3 * epsilon * h)) == 0
    return tuple(map(sp.expand, (a, t, h, b, c)))


def verify_chern_characters():
    x, z, v1, v2, w1 = sp.symbols("x z v1 v2 w1")
    color = (v1, v2, -x - v1 - v2)
    weak = (w1, x - w1)
    color_pairs = tuple(combinations(color, 2))
    b = sum(left * right for left, right in color_pairs)
    c = weak[0] * weak[1]
    roots = (
        tuple(v + w for v in color for w in weak),
        tuple(-w for w in weak),
        tuple(left + right for left, right in color_pairs),
        tuple(-v for v in color),
        (x,),
    )
    assert tuple(map(len, roots)) == RANKS
    first_chern = tuple(sp.expand(sum(row)) for row in roots)
    assert first_chern == tuple(multiplier * x for multiplier in FIRST_CHERN_COEFFICIENTS)

    for epsilon in (1, -1):
        signs = (1, 1, epsilon, epsilon, epsilon)
        expanded = tuple(
            sp.expand(sum((root + sign * z) ** 2 for root in row) / 2)
            for row, sign in zip(roots, signs)
        )
        expected = indices(x**2 / 2, z**2 / 2, x * z, b, c, epsilon)
        assert expanded == tuple(map(sp.expand, expected))

    rank, flavor_c1, flavor_ch2 = sp.symbols("rank flavor_c1 flavor_ch2")
    shared_flavor = tuple(
        rank * sum(root**2 for root in row) / 2 + c1 * flavor_c1 + dim * flavor_ch2
        for row, c1, dim in zip(roots, first_chern, RANKS)
    )
    assert weighted(shared_flavor) == 20 * x * flavor_c1
    print("Chern roots and arbitrary-rank common twist: D = 20 <x c1(F)>")


def verify_integer_images():
    a, t, h, b, c = sp.symbols("a t h b c", integer=True)
    parameters = (a, t, h, b, c)
    full = sp.symbols("I_Q I_L I_u I_d I_e", integer=True)
    for epsilon, coefficient in ((1, 20), (-1, -12)):
        values = indices(*parameters, epsilon)
        assert weighted(values) == coefficient * h
        assert singlet_residual(values) == t + 4 * epsilon * h
        assert recover(values, epsilon) == parameters
        assert tuple(map(sp.expand, indices(*recover(full, epsilon), epsilon))) == full
        assert abs(sp.Matrix(values).jacobian(parameters).det()) == abs(coefficient)
        print(f"epsilon={epsilon:+d}: D = {coefficient} h, Delta = t {4 * epsilon:+d} h")


def intersection(left, right):
    """Evaluate the cup product in the ordered basis 12, 13, 14, 23, 24, 34."""
    l12, l13, l14, l23, l24, l34 = left
    r12, r13, r14, r23, r24, r34 = right
    return l12 * r34 + l34 * r12 - l13 * r24 - l24 * r13 + l14 * r23 + l23 * r14


def verify_geometry_and_lifts():
    m, n, k, t = sp.symbols("m n k t", integer=True)
    x = (m, 0, 0, 0, 0, m * n)
    z = (0, 1, 0, 0, -t, k)
    assert intersection(x, x) == 2 * m**2 * n
    assert intersection(z, z) == 2 * t
    assert intersection(x, z) == m * k

    # Chern roots for the original single line are (-lambda)^3 and (2 lambda, lambda).
    line_square = 2 * n
    a = 9 * n
    b = 3 * line_square
    c = 2 * line_square
    assert indices(a, 0, 0, b, c, -1) == tuple(n * i for i in (3, 5, 12, 3, 9))
    assert weighted(indices(a, t, 3 * k, b, c, -1)) == -36 * k

    # Twisting trace-zero roots by -2y and 3y gives the standard sixfold cover.
    y, v1, v2, w1 = sp.symbols("y v1 v2 w1")
    color = (v1, v2, -v1 - v2)
    weak = (w1, -w1)
    color_c2_shift = sum((v - 2 * y) * (w - 2 * y) - v * w for v, w in combinations(color, 2))
    weak_c2_shift = (weak[0] + 3 * y) * (weak[1] + 3 * y) - weak[0] * weak[1]
    assert sp.expand(color_c2_shift) == 12 * y**2
    assert sp.expand(weak_c2_shift) == 9 * y**2
    b0, c0 = sp.symbols("b0 c0", integer=True)
    assert weighted(indices(36 * n, t, 6 * k, b0 + 24 * n, c0 + 18 * n, -1)) == -72 * k
    print("Two hyperbolic planes give (a,t,h) = (m^2 n,t,m k); m=3,6 give D multiples of 36,72")


def verify_clock_38():
    # Fixed interval-inertia inputs from ch39-sm-clock38-representation-indices.md.
    f1, f2, f3 = 3, 2, 0
    target = (3 * f1, f1 + f2, 3 * f2, 3 * f1, f3)
    assert target == (9, 5, 6, 9, 0)
    delta = singlet_residual(target)
    d = weighted(target)
    assert (delta, d) == (3, -12)
    assert d % 20 != 0

    x = (1, 0, 0, 0, 0, -6)
    z = (0, 1, 0, 0, -7, 1)
    a = intersection(x, x) // 2
    t = intersection(z, z) // 2
    h = intersection(x, z)
    witness = (a, t, h, 5, 2)
    assert recover(target, -1) == witness == (-6, 7, 1, 5, 2)
    assert indices(*witness, -1) == target
    up_minus_down = target[2] - target[3]
    assert a == up_minus_down + d // 4
    for m in (3, 6):
        assert d % (12 * m) != 0 and a % (m * m) != 0
    print(f"Clock 38: indices={target}, D={d}, Delta={delta}, (a,t,h,b,c)={witness}")


if __name__ == "__main__":
    verify_chern_characters()
    verify_integer_images()
    verify_geometry_and_lifts()
    verify_clock_38()
    ranks = (6, 2, 3, 3, 1)
    charges = (1, -3, -4, 2, 6)
    for signs, expected in (((1, 1, 1, 1, 1), 120), ((1, 1, -1, -1, -1), -72)):
        assert sum(r*q*q*s for r,q,s in zip(ranks, charges, signs)) == expected
        assert sum(r*q*s*s for r,q,s in zip(ranks, charges, signs)) == 0
