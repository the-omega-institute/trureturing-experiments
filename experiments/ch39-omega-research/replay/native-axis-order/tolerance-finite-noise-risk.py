"""Exact finite-noise witnesses and three-observation bounds. SymPy 1.14."""

from sympy import Matrix, Rational, simplify, sqrt

a = Rational(1, 2)
b = sqrt(3) / 2
k = simplify(b / (1 - b))
gain = 6 + 2 * k
first_break = 1 / (gain + 1)
second_break = 1 / (6 + k)


def rows_at(t, left=False):
    if not 0 <= t <= 1:
        raise ValueError("Tolerance must lie in [0, 1]")
    if t == 1 and not left:
        return [1] * 6, [1] * 6
    if t == 0 and left:
        return [0] * 6, [0] * 6
    jump = int(bool(t > a or (t == a and not left)))
    capped = min(t / b, 1)
    mixed = (min(t, a) + t) / (1 + a)
    return [t, capped, 1, mixed, jump, 0], [0, jump * capped, 0, mixed, jump, 0]


def require_equal(left, right):
    if simplify(left - right) != 0:
        raise AssertionError((left, right))


def require_le(left, right):
    if simplify(right - left).is_nonnegative is not True:
        raise AssertionError((left, right))


def check_probability(weights):
    require_equal(sum(weights), 1)
    for weight in weights:
        require_le(0, weight)


def check_bounds():
    knots = [(0, False), (a, True), (a, False), (b, False), (1, True)]
    observations = Matrix([rows_at(t, left)[0] for t, left in knots])
    targets = Matrix([rows_at(t, left)[1] for t, left in knots[1:]])
    three = observations[[0, 2, 3], :]
    coefficients = Matrix([
        [0, 0, 0],
        [-a, 1, 0],
        [b - 1, 0, 1],
        [-3 * (1 - b), Rational(3, 2) - b, Rational(3, 2) - b],
    ])
    ranges = [Rational(2, 3), a, b, b]
    slopes = [0, Rational(3, 2), 2 - b, 6 - 5 * b]
    residuals = (targets - coefficients * three).applyfunc(simplify)
    for i, (bound, slope) in enumerate(zip(ranges, slopes, strict=True)):
        for x in residuals.row(i):
            for y in residuals.row(i):
                require_le(x - y, bound)
        require_equal(sum(abs(x) for x in coefficients.row(i)), slope)
        require_le(bound, b)
        require_le(slope, 6 - 5 * b)

    for h, left, right, final_endpoint, target in [
        (first_break, [0, 2 * k, 0, 6, 0, 1], [gain, 0, 1, 0, 0, 0], -1, gain * first_break),
        (second_break, [0, k, 0, 6, 0, 0], [1 / second_break - 1, 0, 1, 0, 0, 0], 0, 1),
    ]:
        p, q = h * Matrix(left), h * Matrix(right)
        check_probability(p)
        check_probability(q)
        difference = observations * (p - q) - h * Matrix([-1, 1, 1, 1, final_endpoint])
        for entry in difference:
            require_equal(entry, 0)
        require_equal((targets * (p - q))[-1], target)
        require_equal(b + (6 - 5 * b) * h, target)

    center = Matrix([0, 0, 0, Rational(1, 5), Rational(1, 3), Rational(7, 15)])
    check_probability(center)
    maximum = Rational(8, 15)
    distances = [abs(simplify(value)) for i in range(6)
                 for value in targets * center - targets.col(i)]
    for distance in distances:
        require_le(distance, maximum)
    require_equal(max(distances), maximum)


if __name__ == '__main__':
    check_bounds()
    print('Exact endpoint witnesses, dual bounds, and the native center passed.')
