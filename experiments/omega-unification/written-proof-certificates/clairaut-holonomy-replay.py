"""Replay one fixed family of rational normal samples for the Clairaut comparisons.

The spherical shooting and the comparison with the curvature coefficient use
floating point. Each quantized normal, bilateral transition, and divisibility
check on the resulting word is exact integer arithmetic.
"""
import math
from functools import reduce
from itertools import count
from operator import mul

ROOT_TWO = math.sqrt(2)
U1 = math.asin(7 / 25) / ROOT_TWO
BASE = ((7, 24, 0, 0), 25)
REFLECTION_NORMAL = (0, -4, 3)
C, ETA = 3 / 5, 4 / 5
IDENTITY = (1, 0, 0, 0)


def f(u):
    return (ROOT_TWO * math.cos(ROOT_TWO * u) - 1) / 2


F1 = f(U1)
P = F1 / (math.sqrt(2) * ETA)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y * w - z * v, z * u - x * w, x * v - y * u)


def qmul(a, b):
    u, v = a[1:], b[1:]
    return (a[0] * b[0] - dot(u, v),
            *(a[0] * y + b[0] * x + w
              for x, y, w in zip(u, v, cross(u, v))))


def conj(a):
    return (a[0], *(-x for x in a[1:]))


def mix(a, b, angle):
    return tuple(math.cos(angle) * x + math.sin(angle) * y
                 for x, y in zip(a, b))


def advance(u, angular_length):
    """One Runge–Kutta step for du/dw=1/H_p(u)."""
    def rate(t):
        width = f(t)
        return width * math.sqrt(width * width - P * P) / P

    h = angular_length
    a = rate(u)
    b = rate(u + h * a / 2)
    c = rate(u + h * b / 2)
    d = rate(u + h * c)
    return u + h * (a + 2 * b + 2 * c + d) / 6


def samples(u, length, intervals):
    values = [u]
    for _ in range(intervals):
        values.append(advance(values[-1], length / intervals))
    return values


def rational_normal(u, direction, grid):
    x = ROOT_TWO * u
    first = math.sin(x)
    rest = [round(grid * math.cos(x) * v / (1 + first))
            for v in direction]
    norm = dot(rest, rest)
    numerator = (grid * grid - norm, *(2 * grid * v for v in rest))
    denominator = grid * grid + norm
    assert dot(numerator, numerator) == denominator ** 2
    return numerator, denominator


def comparisons(scale):
    middle_count = math.ceil(1 / scale)
    middle = samples(U1, scale, middle_count)
    cosine_beta = 1 - (f(middle[-1]) / P) ** 2
    beta = math.acos(cosine_beta)
    q, t = (1, 0, 0), (0, C, ETA)
    middle_end = mix(q, t, scale)
    middle_tangent = mix(t, tuple(-v for v in q), scale)
    last_tangent = mix(middle_tangent, (0, ETA, -C), beta)
    length = math.atan2(middle_end[-1], -last_tangent[-1])
    assert 0 < length < 2 * scale
    last_count = math.ceil(length / scale ** 2)
    last = samples(middle[-1], length, last_count)
    grid = math.ceil(scale ** -4)
    plus = [BASE]
    for j in range(1, middle_count + 1):
        plus.append(rational_normal(middle[j], mix(q, t, scale * j / middle_count), grid))
    for j in range(1, last_count + 1):
        direction = mix(middle_end, last_tangent, length * j / last_count)
        if j == last_count:
            assert abs(direction[-1]) < 1e-13
            direction = (*direction[:-1], 0)
        plus.append(rational_normal(last[j], direction, grid))

    def reflect(vertices):
        reflected = []
        normal_squared = dot(REFLECTION_NORMAL, REFLECTION_NORMAL)
        for numerator, denominator in vertices:
            projection = dot(numerator[1:], REFLECTION_NORMAL)
            vector = (normal_squared * numerator[0],
                      *(normal_squared * x - 2 * projection * v
                        for x, v in zip(numerator[1:], REFLECTION_NORMAL)))
            denominator *= normal_squared
            reduction = math.gcd(denominator, *vector)
            reflected.append((tuple(x // reduction for x in vector), denominator // reduction))
        assert reflected[0] == BASE
        return reflected

    # First comparison: exact rational sign reflection (normal z).
    minus = [((n[0], n[1], n[2], -n[3]), d) for n, d in plus]
    assert minus[-1] == plus[-1]
    first = plus + list(reversed(minus))[1:]
    # Second comparison: reflect both routes in the plane containing q,t.
    # Reuse the common endpoint exactly after stereographic rounding.
    plus_rotated, minus_rotated = reflect(plus), reflect(minus)
    assert plus_rotated[-1] == minus_rotated[-1]
    second = plus_rotated + list(reversed(minus_rotated))[1:]
    return first, second


def edges(path):
    for (n, a), (m, b) in zip(path, path[1:]):
        scale = a * b
        # These endpoint and angle bounds put the whole minor arc in the regular belt.
        assert 2 * abs(n[0]) < a and 2 * abs(m[0]) < b
        normal_dot = dot(n, m)
        assert 2 * normal_dot >= scale
        left, right = qmul(m, conj(n)), qmul(conj(n), m)
        left = (left[0] + scale, *left[1:])
        right = (right[0] + scale, *right[1:])
        divisor = 2 * scale * (scale + normal_dot)
        assert divisor > 0 and dot(left, left) == dot(right, right) == divisor
        moved = qmul(left, qmul(n, right))
        assert tuple(b * x for x in moved) == tuple(divisor * a * x for x in m)
        yield left, right, divisor


def left_product(edges_word):
    product = IDENTITY
    for left, _, _ in edges_word:
        product = qmul(left, product)
        common = math.gcd(*product)
        product = tuple(x // common for x in product)
    return product


def lifted(product):
    scale = max(abs(x) for x in product)
    v = tuple(x / scale for x in product)
    norm = math.sqrt(dot(v, v))
    return tuple(x / norm for x in v)


def curvature_coefficients():
    alpha = F1 * math.sqrt(F1 * F1 - P * P) / P
    v = (alpha, F1 * C, F1 * ETA)
    w = (alpha, F1 * C, -F1 * ETA)
    curvature = (math.cos(ROOT_TWO * U1) ** 2 / F1 ** 2,
                 ROOT_TWO * math.cos(ROOT_TWO * U1) / F1,
                 ROOT_TWO * math.cos(ROOT_TWO * U1) / F1)
    a = tuple(x * y for x, y in zip(cross(v, w), curvature))
    plane = tuple(v / 5 for v in REFLECTION_NORMAL)
    b = tuple(-x + 2 * dot(a, plane) * y for x, y in zip(a, plane))
    bracket = cross(a, b)
    hopf = cross(bracket, (1, 0, 0))
    return math.sqrt(dot(bracket, bracket)), math.sqrt(dot(hopf, hopf))


def guard_replay(word):
    denominators = [d for _, _, d in word]
    product = reduce(mul, denominators, 1)
    primes = []
    for candidate in count(3, 2):
        if all(candidate % p for p in range(2, math.isqrt(candidate) + 1)):
            if product % candidate:
                primes.append(candidate)
                if len(primes) == 4:
                    break
    size = len(word)
    tags = [primes[2 * (i % 2)] ** i * primes[2 * (i % 2) + 1] ** (size - i)
            for i in range(size)] + [1]
    pointer = (24, -7, 0, 0)
    state = tuple(tags[0] * product * x for x in pointer)
    for i, (left, right, divisor) in enumerate(word):
        content = math.gcd(*state)
        eligible = [j for j in range(size) if content % tags[j] == 0]
        assert eligible == [i]
        numerator = qmul(left, qmul(state, right))
        divisor *= tags[i]
        next_state = tuple(tags[i + 1] * x for x in numerator)
        assert all(x % divisor == 0 for x in next_state)
        state = tuple(x // divisor for x in next_state)
    content = math.gcd(*state)
    assert all(content % tag for tag in tags[:-1])
    assert state != tuple(product * x for x in pointer)
    left = left_product(word)
    n = BASE[0]
    right = qmul(conj(n), qmul(conj(left), n))
    ambient_denominator = dot(n, n) * dot(left, left)
    ambient_numerator = qmul(left, qmul(pointer, right))
    assert tuple(ambient_denominator * x for x in state) == tuple(
        product * x for x in ambient_numerator)
    return tuple(primes)


def main():
    target, hopf_target = curvature_coefficients()
    print(f"curvature bracket norm: {target:.9f}; Hopf component norm: {hopf_target:.9f}")
    for scale in (0.08, 0.04, 0.02, 0.01):
        first, second = comparisons(scale)
        a, b = list(edges(first)), list(edges(second))
        n = BASE[0]
        raw_a, raw_b = (qmul(conj(n), qmul(left_product(loop), n)) for loop in (a, b))
        norm_a, norm_b = dot(raw_a, raw_a), dot(raw_b, raw_b)
        assert raw_a[0] > 0 and raw_b[0] > 0
        assert raw_a[0] ** 2 * norm_b == raw_b[0] ** 2 * norm_a
        # A finite-order rational rotation has integer trace. These traces lie in (2, 3).
        assert 3 * norm_a < 4 * raw_a[0] ** 2 < 4 * norm_a
        assert 3 * norm_b < 4 * raw_b[0] ** 2 < 4 * norm_b
        assert any(cross(raw_a[1:], raw_b[1:]))

        meridian = (0, -1, 0, 0)  # Left-trivialized at BASE.
        ab, ba = qmul(raw_a, raw_b), qmul(raw_b, raw_a)
        assert ab[0] == ba[0] and dot(ab, ab) == dot(ba, ba)
        assert qmul(ab, qmul(meridian, conj(ab))) != qmul(ba, qmul(meridian, conj(ba)))

        h, j = lifted(raw_a), lifted(raw_b)
        relative = qmul(h, qmul(j, qmul(conj(h), conj(j))))
        normalized = 2 * math.sqrt(dot(relative[1:], relative[1:])) / scale ** 4
        first_order, second_order = qmul(h, j), qmul(j, h)
        image_one = qmul(first_order, qmul(meridian, conj(first_order)))
        image_two = qmul(second_order, qmul(meridian, conj(second_order)))
        hopf_gap = math.dist(image_one[1:], image_two[1:]) / scale ** 4
        print(f"D={scale:g}: ({len(a)}, {len(b)}) edges, scaled commutator "
              f"{normalized:.9f}, scaled Hopf gap {hopf_gap:.9f}")
        assert abs(normalized - target) < 0.3 * scale
        assert abs(hopf_gap - hopf_target) < 0.3 * scale
        if scale == 0.08:
            # Temporal path order reverses the order of matrix multiplication.
            path = list(reversed(second)) + list(reversed(first))[1:] + second[1:] + first[1:]
            word = list(edges(path))
            print(f"{len(word)} exact tagged transitions, primes {guard_replay(word)}, "
                  "closed Spin action and halt verified")
    print("Exact rational rotation traces, nonparallel axes and order-sensitive Hopf images verified")


if __name__ == "__main__":
    main()
