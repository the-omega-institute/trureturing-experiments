"""Exact rational controls for fixed-table interpolation and the tilted-plane bound."""
from fractions import Fraction as Q
from itertools import product
from math import gcd


SIGNS = tuple(sigma for sigma in product((1, -1), repeat=3)
              if sigma[0] * sigma[1] * sigma[2] == 1)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e - b*f - c*g - d*h,
            a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f,
            a*h + b*g - c*f + d*e)


def dot(left, right):
    return sum(u * v for u, v in zip(left, right, strict=True))


def direction(sigma, a, b):
    x, y, z = sigma
    norm = a*a + 3*b*b
    launch = (a, b*x, b*y, b*z)
    conjugate = (a, -b*x, -b*y, -b*z)
    imaginary = (x*(b*b - a*a), 2*y*b*(a-b), -2*z*b*(a+b))
    assert multiply(multiply(conjugate, (0, -x, 0, 0)), launch) == (0, *imaginary)
    assert dot(imaginary, imaginary) == norm*norm
    assert dot(imaginary, sigma) == -norm
    return tuple(Q(value, norm) for value in imaginary)


def parameters(chart, k, m):
    divisor = gcd(k, m)
    pair = (m // divisor, k // divisor)
    return pair if chart == "real" else pair[::-1]


def interpolate(sigma, chart, t, m):
    grid_index = m * t
    lower = grid_index.numerator // grid_index.denominator
    fraction = grid_index - lower
    lower_pair = parameters(chart, lower, m)
    if fraction == 0:
        return ((Q(1), direction(sigma, *lower_pair)),)
    upper_pair = parameters(chart, lower + 1, m)
    assert all(gcd(a, b) == 1 and a*a + 3*b*b <= 4*m*m
               for a, b in (lower_pair, upper_pair))
    assert lower / Q(m) <= t <= (lower + 1) / Q(m)
    assert (1 - fraction)*Q(lower, m) + fraction*Q(lower + 1, m) == t
    return ((1 - fraction, direction(sigma, *lower_pair)),
            (fraction, direction(sigma, *upper_pair)))


def moment(mixture, i, j):
    return sum(weight * w[i] * w[j] for weight, w in mixture)


def square_projection(mixture, axis):
    return sum(weight * dot(axis, w)**2 for weight, w in mixture) / dot(axis, axis)


def verify_interpolation():
    maximum_error = Q(0)
    checks = 0
    for sigma, chart, m in product(SIGNS, ("real", "imaginary"), (8, 16, 32, 64)):
        t = Q(2, 5) if chart == "real" else Q(-2, 5)
        ideal = direction(sigma, *parameters(chart, t.numerator, t.denominator))
        bracket = interpolate(sigma, chart, t, m)
        assert len(bracket) == 2 and all(weight > 0 for weight, _ in bracket)
        assert sum(weight for weight, _ in bracket) == 1
        squared_matrix_error = sum(
            (moment(bracket, i, j) - ideal[i]*ideal[j])**2
            for i, j in product(range(3), repeat=2)
        )
        assert squared_matrix_error <= Q(9, m*m)**2

        axis_i = (1, 0, 0)
        axis_b = (0, ideal[1], ideal[2])
        normal = (0, -ideal[2], ideal[1])
        hold_direction = direction(sigma, 1, 0)
        first_square = ideal[0]**2
        assert 0 <= first_square < Q(1, 2)
        weight = 1 / (2*(1 - first_square))
        real_mixture = ((1 - weight, hold_direction), (weight, ideal))
        grid_mixture = ((1 - weight, hold_direction),
                        *((weight*p, w) for p, w in bracket))
        for axis in (axis_i, axis_b):
            assert square_projection(real_mixture, axis) == Q(1, 2)
            error = abs(1 - 2*square_projection(grid_mixture, axis))
            assert error <= Q(18, m*m)
            maximum_error = max(maximum_error, m*m*error)
        assert 0 <= square_projection(grid_mixture, normal) <= Q(3, m*m)
        checks += 1
    for sigma, chart, t in product(SIGNS, ("real", "imaginary"), (Q(-1), Q(0), Q(1))):
        assert interpolate(sigma, chart, t, 4) == (
            (Q(1), direction(sigma, *parameters(chart, t.numerator, t.denominator))),
        )
    print(f"Both charts: {checks} exact quadratic controls; "
          f"maximum grid-size-squared times relative error {float(maximum_error):.6f}.")


def verify_tilt():
    checks = 0
    for h, sigma in product((1, 2, 4, 8, 16, 32, 64), SIGNS):
        tilt = Q(1, 8*h)
        for a, b in product(range(-h, h + 1), repeat=2):
            norm = a*a + 3*b*b
            if norm > h*h or gcd(a, b) != 1:
                continue
            w = direction(sigma, a, b)
            if w[2] == 0:
                assert sorted(map(abs, w)) == [0, 0, 1]
            else:
                assert abs(w[2]) >= Q(1, 2*h)
            normal_square = (w[2] + tilt*(w[0] + w[1]))**2 / (1 + 2*tilt*tilt)
            assert normal_square >= Q(1, 256*h*h)
            checks += 1
    print(f"Tilted planes: {checks:,} exact launch–height checks across all four families.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization so checks are enabled.")
    verify_interpolation()
    verify_tilt()
