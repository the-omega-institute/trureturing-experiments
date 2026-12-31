"""Exact controls for native half-turn parameter extraction and fixed-plane launches."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt


SIGNS = tuple(product((1, -1), repeat=3))


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e - b*f - c*g - d*h,
            a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f,
            a*h + b*g - c*f + d*e)


def conjugate(v):
    return (v[0], *(-x for x in v[1:]))


def extract(state, left_twice, sigma):
    """Read a primitive parameter from a nonzero residual coordinate."""
    endpoint_right_twice = multiply((0, -sigma[0], 0, 0), (1, *sigma))

    def residual(payload):
        left = multiply(left_twice, payload)
        right = multiply(payload, endpoint_right_twice)
        return tuple(a - b for a, b in zip(left, right, strict=True))

    first = residual(state)
    second = residual(multiply(state, (0, *sigma)))
    first_coord, second_coord = next((a, b) for a, b in zip(first, second, strict=True)
                                     if a or b)
    divisor = gcd(first_coord, second_coord)
    a, b = second_coord // divisor, first_coord // divisor
    assert all(a*u == b*v for u, v in zip(first, second, strict=True))
    return a, b


def direction(sigma, a, b):
    launch = (a, *(b*s for s in sigma))
    norm_squared = a*a + 3*b*b
    relative = multiply(multiply(conjugate(launch), (0, -sigma[0], 0, 0)), launch)
    assert relative[0] == 0
    return tuple(Q(x, norm_squared) for x in relative[1:])


def verify_extraction():
    counts = {(left, right): 0 for left, right in product(SIGNS, repeat=2)}
    exceptional = 0
    for h in (1, 2, 3, 4):
        for state in product(range(-h, h + 1), repeat=4):
            norm_squared = sum(x*x for x in state)
            if not 0 < norm_squared <= h*h:
                continue
            for left, right in counts:
                image_four = multiply(multiply((1, *left), state), conjugate((1, *right)))
                relative = multiply(conjugate(state), image_four)
                if relative[0] != 0:
                    continue
                a, b = extract(state, (1, *left), right)
                assert gcd(a, b) == 1 and max(a*a, b*b) <= 48*norm_squared
                observed = tuple(Q(x, 4*norm_squared) for x in relative[1:])
                assert direction(right, a, b) == observed

                if right[0]*right[1]*right[2] == -1:
                    sigma = tuple(-s for s in right)
                    b = -b
                    observed = tuple(-x for x in observed)
                else:
                    sigma = right
                assert direction(sigma, a, b) == observed
                i, j, k = observed
                norm = a*a + 3*b*b
                assert j == Q(2*sigma[1]*b*(a-b), norm)
                assert k == Q(-2*sigma[2]*b*(a+b), norm)
                if j != 0:
                    slope = Q(-sigma[1]*sigma[2]*(a+b), a-b)
                    assert k/j == slope and slope.denominator <= 14*h
                elif b == 0:
                    assert abs(i) == 1 and k == 0
                    exceptional += 1
                else:
                    assert a == b and k != 0
                counts[left, right] += 1
    assert all(counts.values())
    print(f"Reconstructed {sum(counts.values()):,} adjacent half-turns over all 64 "
          f"factor pairs, including {exceptional:,} coordinate i endpoints.")


def slope_launch(slope):
    p, q = slope.numerator, slope.denominator
    gamma = 1 if p > 0 else -1
    sigma = (gamma, 1, gamma)
    a, b = p - gamma*q, p + gamma*q
    divisor = gcd(a, b)
    i, j, k = direction(sigma, a // divisor, b // divisor)
    assert j != 0 and k/j == slope
    assert sum(x*x for x in (i, j, k)) == 1 and abs(i) <= Q(1, 3)
    weight = 1 / (2*(1-i*i))
    assert Q(1, 2) <= weight <= Q(9, 16)
    assert (1-weight) + weight*i*i == Q(1, 2)
    return weight, j, k


def verify_slopes():
    for slope in (Q(-7, 5), Q(-2, 3), Q(3, 5), Q(7, 5), Q(1)):
        slope_launch(slope)
    precision = 10**24
    lower = Q(isqrt(2*precision**2), precision)
    upper = lower + Q(1, precision)
    assert lower**2 < 2 < upper**2
    p, q = 1, 1
    previous = Q(1)
    for index in range(1, 9):
        assert p*p - 2*q*q == (-1)**index
        rational = Q(p, q)
        weight, j, k = slope_launch(rational)
        residuals = sorted((k-lower*j, k-upper*j))
        assert residuals[0]*residuals[1] > 0
        excess_upper = Q(2, 3)*weight*max(x*x for x in residuals)
        assert 0 < excess_upper < previous
        assert excess_upper * q**4 < 1
        previous = excess_upper
        p, q = p + 2*q, p + q
    print("Five signed rational slopes and eight Pell launches passed exact controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization so checks are enabled.")
    verify_extraction()
    verify_slopes()
