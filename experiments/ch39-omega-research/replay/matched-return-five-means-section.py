"""Exact lower certificate for a correlated five-mean E/G design."""

from itertools import combinations, product

from sympy import Matrix, Rational, ones


RATIO_LOWER = Rational(5801079872637440, 10**17)
RATIO_UPPER = Rational(5801079872637441, 10**17)
COEFFICIENT = Rational(14621, 20000)
HALF = Rational(1, 2)
THREE_QUARTERS = Rational(3, 4)
POSITIONS = [
    (1, HALF), (-1, HALF), (HALF, THREE_QUARTERS), (-HALF, THREE_QUARTERS),
    (1, -HALF), (-1, -HALF), (HALF, -THREE_QUARTERS), (-HALF, -THREE_QUARTERS),
]


def quotient_matrix():
    """Coordinates are horizontal displacement and three directions in the kernel."""
    scale = 10**6
    even = [Rational(a, scale) for a in (-1016, 184, -13684883, scale)]
    odd_one = [Rational(a, scale) for a in (-183292, scale, 378246, 0)]
    odd_two = [Rational(a, scale) for a in (32, 0, -13919673, scale)]
    return Matrix([
        [x, y, even[j // 2], (-1)**j * odd_one[j // 2], (-1)**j * odd_two[j // 2]]
        for j, (x, y) in enumerate(POSITIONS)
    ])


def sine_squared(tangent):
    return 4 * tangent**2 / (1 + tangent**2)**2


def main():
    slopes = (RATIO_LOWER, RATIO_UPPER)
    assert sine_squared(slopes[0]) < Rational(405317, 30313442) < sine_squared(slopes[1])
    assert COEFFICIENT > Rational(7306996, 10**7)
    targets = tuple(1 + COEFFICIENT * slope for slope in slopes)
    slabs = quotient_matrix()
    kernel = slabs[:, 2:]
    assert kernel.rank() == 3
    reports = Matrix.hstack(*kernel.T.nullspace()).T
    assert reports.rank() == 5 and (reports * Matrix([(1, x, y) for x, y in POSITIONS])).rank() == 3

    rejected = certified = 0
    constant = ones(5, 1)
    for indices in combinations(range(8), 5):
        active = slabs[list(indices), :]
        if active.det() == 0:
            continue
        inverse = active.inv()
        for signs in product((-1, 1), repeat=5):
            vertices = tuple(inverse * (q * Matrix(signs) - constant) for q in targets)
            readings = tuple(ones(8, 1) + slabs * vertex for vertex in vertices)
            if any(
                all(sign * reading[row] > target for reading, target in zip(readings, targets))
                for row in range(8)
                for sign in (-1, 1)
            ):
                rejected += 1
                continue

            # Each coordinate is affine in the true ratio on the certified interval.
            horizontal_norm_squared = sum(max(abs(v[i]) for v in vertices)**2 for i in range(2))
            assert horizontal_norm_squared < RATIO_LOWER**2
            certified += 1

    assert certified
    print(f"E/G coefficient {COEFFICIENT} certified at the actual ratio, using the full correlated noise cube.")
    print(f"Excluded {rejected} slab vertices and verified {certified} possible vertices.")


if __name__ == "__main__":
    main()
