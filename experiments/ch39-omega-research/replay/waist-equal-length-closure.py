from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path


arithmetic = run_path(str(Path(__file__).with_name("rational-spin-two-squares.py")))
multiply = arithmetic["product"]
conjugate = arithmetic["conjugate"]
dot = arithmetic["dot"]
identity = arithmetic["identity"]


def rational(coordinates, denominator=1):
    return tuple(Fraction(value, denominator) for value in coordinates)


def scale(factor, quaternion):
    return tuple(factor * coordinate for coordinate in quaternion)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def cross(left, right):
    return (0, *multiply(left, right)[1:])


def closed_return(path):
    result = identity
    for source, target in zip(path, path[1:] + path[:1]):
        result = multiply(add(identity, multiply(conjugate(target), source)), result)
    return result


start = rational((0, 41, -24, 12), 49)
first_joint = rational((0, 1, 0, 0))
second_joint = rational((0, 31, 12, 24), 41)
end = rational((0, 31, 36, 12), 49)
single_joint = rational((0, 961, -612, 1236), 1681)
once = (start, single_joint, end)
twice = (start, first_joint, second_joint, end)
assert all(dot(normal, normal) == 1 for normal in once + twice)

alpha = dot(start, first_joint)
beta = dot(first_joint, second_joint)
sine_beta_squared = 1 - beta**2
assert alpha == Fraction(41, 49) and beta == Fraction(31, 41)
assert 1 - alpha**2 == alpha**2 * sine_beta_squared
assert dot(second_joint, end) == alpha
assert dot(start, second_joint) == alpha * beta
assert dot(first_joint, end) == alpha * beta
assert dot(start, single_joint) == alpha
cosine_sum = alpha * (beta - sine_beta_squared)
assert dot(single_joint, end) == cosine_sum == Fraction(551, 2009)
assert dot(start, end) == alpha * cosine_sum == Fraction(551, 2401)
open_overlaps = [prod(dot(a, b) for a, b in zip(path, path[1:])) for path in (once, twice)]
assert open_overlaps[0] / open_overlaps[1] == Fraction(551, 1271)

once_return = rational((1960, -369, 216, -108), 2009)
assert dot(once_return, once_return) == 1
assert closed_return(once) == scale(Fraction(460800, 98441) / once_return[0], once_return)
assert closed_return(twice) == scale(Fraction(25920, 2401), identity)

closure = rational((441, 41, -24, 12))
assert dot(closure, closure) == 82 * 49**2
assert multiply(closure, once_return) == conjugate(closure)
for x, y in ((Fraction(1, 3), Fraction(1, 3)), (Fraction(5, 6), Fraction(-9, 10))):
    cosine_x, sine_x = (1 - x**2) / (1 + x**2), 2 * x / (1 + x**2)
    cosine_y, sine_y = (1 - y**2) / (1 + y**2), 2 * y / (1 + y**2)
    triangle = (first_joint, (0, cosine_x, sine_x, 0), (0, cosine_y, 0, sine_y))
    assert closed_return(triangle) == scale(8 / ((1 + x**2) * (1 + y**2)), (1, x * y, 0, 0))
assert multiply(multiply(rational((2, 1, 0, 0)), rational((2, 1, 0, 0))),
                rational((4, 3, 0, 0))) == (0, 25, 0, 0)

doubled_units = {
    tuple(2 * sign if column == axis else 0 for column in range(4))
    for axis in range(4)
    for sign in (-1, 1)
} | set(product((-1, 1), repeat=4))
assert len(doubled_units) == 24
trace_gaps = {
    unit: abs(multiply(unit, once_return)[0] ** 2 - unit[0] ** 2)
    for unit in doubled_units
}
minimum_gap = min(trace_gaps.values())
assert minimum_gap == Fraction(16056, 4036081)
assert {unit for unit, gap in trace_gaps.items() if gap == minimum_gap} == {
    (1, 1, 1, -1),
    (-1, -1, -1, 1),
}
stabilizing_factors = {
    unit
    for unit in doubled_units
    if multiply(multiply(start, unit), conjugate(start)) in doubled_units
}
assert stabilizing_factors == {(2, 0, 0, 0), (-2, 0, 0, 0)}
based_gap = min(trace_gaps[unit] for unit in stabilizing_factors)
assert based_gap == Fraction(324, 1681)

signed_coordinate = 2 * once_return[0] * Fraction(441, 2009)
assert signed_coordinate == Fraction(720, 1681)
score_gap_factor = ((4 + signed_coordinate) ** 2 - 16) / 25
assert score_gap_factor == Fraction(2040192, 14128805)

axis = cross(first_joint, second_joint)
assert single_joint == add(scale(beta, second_joint), axis)
triangle_tangent = alpha * sine_beta_squared / ((1 + alpha) * (1 + beta))
assert triangle_tangent == Fraction(1, 9)
relative_scalar = (1 - triangle_tangent**2) / (1 + triangle_tangent**2)
relative_axis = 2 * triangle_tangent / (1 + triangle_tangent**2)
relative_lift = add(scale(relative_scalar, identity), scale(relative_axis, start))
assert dot(relative_lift, relative_lift) == 1
assert 2 * relative_scalar * relative_axis == signed_coordinate
third_leg_parameters = [Fraction(41, 180)] + [Fraction(1, n) for n in range(16, 80)]
for t in third_leg_parameters:
    denominator = 1 + t**2 * sine_beta_squared
    third_cosine = (1 - t**2 * sine_beta_squared) / denominator
    third_sine_ratio = 2 * t / denominator
    far_end = add(scale(third_cosine, second_joint), scale(-third_sine_ratio, axis))
    single_cosine = beta * third_cosine - third_sine_ratio * sine_beta_squared
    assert 0 < single_cosine < 1 and alpha != third_cosine
    assert dot(far_end, far_end) == 1
    assert dot(second_joint, far_end) == third_cosine
    assert dot(first_joint, far_end) == beta * third_cosine
    assert dot(single_joint, far_end) == single_cosine
    endpoint = dot(start, far_end)
    assert endpoint == alpha * single_cosine
    total_cosine = alpha * beta * third_cosine - sine_beta_squared * (
        alpha * third_sine_ratio
        + beta * alpha * third_sine_ratio
        + third_cosine * alpha
    )
    assert max(0, total_cosine) < endpoint <= (1 + total_cosine) / 2
    assert (1 + total_cosine) * (1 + 2 * endpoint - total_cosine) == (
        alpha + single_cosine
    ) ** 2
    assert (1 - total_cosine) * (1 - 2 * endpoint + total_cosine) == (
        alpha - single_cosine
    ) ** 2
    single = closed_return((start, single_joint, far_end))
    reflection_scale = (alpha - single_cosine) / (1 - endpoint)
    swapped = add(single_joint, scale(-reflection_scale, add(start, scale(-1, far_end))))
    assert dot(swapped, swapped) == 1
    assert dot(start, swapped) == single_cosine and dot(swapped, far_end) == alpha
    assert dot(cross(start, first_joint), swapped) > 0
    assert dot(cross(second_joint, far_end), swapped) > 0
    assert closed_return((start, swapped, far_end)) == single
    double = closed_return((start, first_joint, second_joint, far_end))
    relative = multiply(double, conjugate(single))
    assert relative[0] > 0
    assert relative == scale(relative[0] / relative_lift[0], relative_lift)
    if t == Fraction(41, 180):
        assert far_end == rational((0, 682, 510, 405), 943)
        assert dot(start, far_end) == Fraction(502, 1127)

for scale_denominator in range(16, 80):
    v = Fraction(1, scale_denominator)
    t, z = 2 * v / (1 + v**2), (1 - v**2) / (1 + v**2)
    x, s = (1 - t**2) / (1 + t**2), 2 * t / (1 + t**2)
    c = 1 - 2 * (1 - x) / (1 + x**2)
    w = 1 + 2 * x * (1 - x) / (1 + x**2)
    d = 2 * s * z / ((1 + x**2) * (1 + t**2))
    assert c**2 + w**2 == 2
    assert 1 - c**2 == d**2 * (1 + t**2)
    center = first_joint
    next_center = (0, c, d, d * t)
    normal = cross(center, next_center)
    a = 1 / w
    b = a * (c - 1 + c**2)
    path_start = scale(a, add(center, normal))
    path_end = scale(a, add(next_center, scale(-1, normal)))
    endpoint = a * b
    sine_product = a**2 * (1 - c**2) * (1 + c)
    plane = add(scale(a - endpoint * b, path_start), scale(b - endpoint * a, path_end))
    transverse = scale(sine_product, cross(path_start, path_end))
    matching_joint = scale(1 / (1 - endpoint**2), add(plane, transverse))
    assert all(dot(normal, normal) == 1
               for normal in (path_start, center, next_center, path_end, matching_joint))
    assert dot(path_start, center) == dot(next_center, path_end) == a
    assert dot(path_start, next_center) == dot(center, path_end) == a * c
    assert dot(path_start, path_end) == endpoint
    assert dot(path_start, matching_joint) == a and dot(matching_joint, path_end) == b
    single = closed_return((path_start, matching_joint, path_end))
    double = closed_return((path_start, center, next_center, path_end))
    half_angle_tangent = sine_product / ((1 + a) * (1 + b))
    assert double[0] > 0 and double[1:] == (0, 0, 0)
    assert single == scale(single[0], add(identity, scale(-half_angle_tangent, path_start)))

start = rational((0, 12, 0, 5), 13)
first_joint = rational((0, 1, 0, 0))
second_joint = rational((0, 5, 12, 0), 13)
end = rational((0, 55, 132, 24), 145)
single_joint = rational((0, 2505, 2184, 5480), 6409)
once = (start, single_joint, end)
twice = (start, first_joint, second_joint, end)
assert all(dot(normal, normal) == 1 for normal in once + twice)
triple_cosines = [dot(a, b) for a, b in zip(twice, twice[1:])]
pair_cosines = [dot(a, b) for a, b in zip(once, once[1:])]
assert triple_cosines == [Fraction(12, 13), Fraction(5, 13), Fraction(143, 145)]
assert pair_cosines == [Fraction(20, 29), Fraction(3, 5)]
assert dot(start, second_joint) == triple_cosines[0] * triple_cosines[1]
assert dot(first_joint, end) == triple_cosines[1] * triple_cosines[2]
assert dot(start, end) == prod(pair_cosines) == Fraction(12, 29)
assert dot(start, end) > prod(triple_cosines)
assert prod(pair_cosines) / prod(triple_cosines) == Fraction(13, 11)
assert Fraction(13, 11) < min(Fraction(11, 9), Fraction(16, 13))
# The logarithm series and dyadic zero-count bound give exact conservative
# separation estimates for two imperfectly registered finite prime windows.
assert 2 * sum(Fraction(5, 6)**(2*k + 1) / (2*k + 1) for k in range(5)) > Fraction(7, 3)
assert 13**3 < 47**2 and Fraction(27, 10)**10 > 16387
shell_ratio = Fraction(1, 8)
tail_bound = Fraction(19200) / Fraction(8192, 12)**3 * (
    10 / (1 - shell_ratio) + shell_ratio / (1 - shell_ratio)**2
)
assert tail_bound < Fraction(7, 10000)
assert Fraction(1, 141) - Fraction(6, 4096) - 2*tail_bound > Fraction(1, 250)
assert dot(cross(start, first_joint), single_joint) == Fraction(840, 6409)
assert dot(cross(second_joint, end), single_joint) == Fraction(3168, 83317)
for cosines, sines in (
    (triple_cosines, [Fraction(5, 13), Fraction(12, 13), Fraction(24, 145)]),
    (pair_cosines, [Fraction(21, 29), Fraction(4, 5)]),
):
    assert all(cosine**2 + sine**2 == 1 for cosine, sine in zip(cosines, sines))
    lift = identity
    for cosine, sine in zip(cosines, sines):
        lift = multiply(lift, (cosine, sine, 0, 0))
    assert lift == rational((-24, 143, 0, 0), 145)
relative = multiply(closed_return(twice), conjugate(closed_return(once)))
assert relative[0] > 0
expected = scale(Fraction(1, 13), add(scale(12, identity), scale(5, start)))
assert dot(expected, expected) == 1
assert relative == scale(relative[0] / expected[0], expected)

# Convert the two rational-square equations to a Weierstrass cubic.
elliptic_a, elliptic_b, elliptic_c = -113288, -4526548471104, 3753603812724226560
eta = Fraction(20332, 14)


def elliptic_image(parameter, first_root, second_root):
    assert first_root**2 == 289 + 598 * parameter + 49 * parameter**2
    assert second_root**2 == 49 - 598 * parameter + 289 * parameter**2
    x = (first_root - 17) / parameter if parameter else Fraction(299, 17)
    y = second_root * (x**2 - 49)
    assert (598 - 34 * x) / (x**2 - 49) == parameter
    u = y + 7 * x**2 + eta * x
    inverse_factor = eta**2 + 28322 - 14 * u
    assert inverse_factor != 0
    v = 2 * inverse_factor * x - 2 * eta * u + 12748164
    image_x, image_y = 56 * u, 56 * v
    assert image_y**2 == image_x**3 + elliptic_a * image_x**2 + elliptic_b * image_x + elliptic_c
    return image_x, image_y


def reduced_add(left, right, curve, prime):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    other_x, other_y = right
    if x == other_x and (y + other_y) % prime == 0:
        return None
    a, b, _ = curve
    if x == other_x:
        slope = (3 * x**2 + 2 * a * x + b) * pow(2 * y, -1, prime)
    else:
        slope = (other_y - y) * pow(other_x - x, -1, prime)
    sum_x = (slope**2 - a - x - other_x) % prime
    return sum_x, (slope * (x - sum_x) - y) % prime


base = elliptic_image(Fraction(0), Fraction(17), Fraction(7))
other = elliptic_image(Fraction(1, 12), Fraction(221, 12), Fraction(13, 12))
curve = (elliptic_a, elliptic_b, elliptic_c)


def reduced_count(curve, prime):
    a, b, c = curve
    discriminant = a**2 * b**2 - 4 * b**3 - 4 * a**3 * c - 27 * c**2 + 18 * a * b * c
    assert discriminant % prime != 0
    squared = [y**2 % prime for y in range(prime)]
    return 1 + sum(
        squared.count((x**3 + a * x**2 + b * x + c) % prime)
        for x in range(prime)
    )


def reduce_fractions(values, prime):
    return tuple(value.numerator * pow(value.denominator, -1, prime) % prime for value in values)


for prime, expected_count in ((23, 32), (31, 40)):
    assert reduced_count(curve, prime) == expected_count
prime = 23
first, second = [reduce_fractions(point, prime) for point in (base, other)]
multiple = reduced_add(second, (first[0], -first[1] % prime), curve, prime)
assert multiple == (4, 12)
for _ in range(3):
    multiple = reduced_add(multiple, multiple, curve, prime)
assert multiple == (3, 0) and reduced_add(multiple, multiple, curve, prime) is None


def positive_match_curve(a, b):
    delta = 1 - b**2
    sum_cosine = a * (b - delta)
    sum_sine_ratio = a * (b + 1)
    sum_tangent = sum_sine_ratio / (1 + sum_cosine)
    difference_cosine = a * (b + delta)
    angular_coefficient = delta * (2 * a + sum_sine_ratio)
    plus = (1 + difference_cosine, 2 * angular_coefficient, delta * (1 - difference_cosine))
    minus = (1 - difference_cosine, -2 * angular_coefficient, delta * (1 + difference_cosine))
    polynomial = [
        sum(delta * plus[i] * minus[j] for i in range(3) for j in range(3) if i + j == degree)
        for degree in range(5)
    ]
    e, d, c, b4, a4 = polynomial
    origin_root = (a**2 - b**2) / (sum_tangent * (1 + sum_cosine))
    assert origin_root**2 == e
    parameter = -a / (1 + a)
    lift = (a**2 - sum_cosine**2) * (1 + delta * parameter**2)**2 / (
        (1 - delta * sum_tangent * parameter) * (sum_tangent + parameter) * (1 + sum_cosine)
    )
    assert lift**2 == sum(value * parameter**i for i, value in enumerate(polynomial))
    x = (2 * origin_root * (lift + origin_root) + d * parameter) / parameter**2
    y = (2 * (x**2 - 4 * origin_root**2 * a4) * parameter
         - 2 * d * x - 4 * origin_root**2 * b4) / (4 * origin_root)
    curve = (
        c,
        b4 * d - 4 * origin_root**2 * a4,
        origin_root**2 * b4**2 + a4 * d**2 - 4 * origin_root**2 * a4 * c,
    )
    assert y**2 == x**3 + curve[0] * x**2 + curve[1] * x + curve[2]
    return curve, (x, y)


pinned_curve, pinned_point = positive_match_curve(Fraction(41, 49), Fraction(31, 41))
for prime, reduced_curve, reduced_point, expected_count in (
    (17, (2, 9, 2), (4, 7), 24),
    (31, (16, 25, 20), (11, 11), 40),
):
    assert reduce_fractions(pinned_curve, prime) == reduced_curve
    assert reduce_fractions(pinned_point, prime) == reduced_point
    assert reduced_count(reduced_curve, prime) == expected_count
fourth = (4, 7)
for _ in range(2):
    fourth = reduced_add(fourth, fourth, (2, 9, 2), 17)
assert fourth == (12, 16)
assert reduced_add(fourth, reduced_add(fourth, fourth, (2, 9, 2), 17), (2, 9, 2), 17) is None

for index in range(1, 65):
    v = Fraction(236, 1 + 527 * index)
    half_sine, half_cosine = 2 * v / (1 + v**2), (1 - v**2) / (1 + v**2)
    x, y = (1 - half_sine**2) / (1 + half_sine**2), 2 * half_sine / (1 + half_sine**2)
    b = 1 - 2 * (1 - x) / (1 + x**2)
    w = 1 + 2 * x * (1 - x) / (1 + x**2)
    a = 1 / w
    direction = 2 * y * half_cosine / ((1 + x**2) * (1 + half_sine**2))
    assert b**2 + w**2 == 2 and 1 - b**2 == direction**2 * (1 + half_sine**2)
    assert reduce_fractions((a, b), 17) == reduce_fractions((Fraction(41, 49), Fraction(31, 41)), 17)
    assert reduce_fractions((a, b), 31) == reduce_fractions((Fraction(41, 49), Fraction(31, 41)), 31)
    curve, point = positive_match_curve(a, b)
    for prime in (17, 31):
        assert reduce_fractions(curve + point, prime) == reduce_fractions(pinned_curve + pinned_point, prime)

print("Exact rational waist returns verified.")
print("Native trace gaps over all right factors and based words:", minimum_gap, based_gap)
print("Signed comparison and paired-zero score factor:", signed_coordinate, score_gap_factor)
print("Exact turns, vertices, and registered returns verified at 64 small rational scales.")
print("The same signed relative return was verified at 65 asymmetric third-leg choices.")
print("The positive-sign example has equal lengths, distinct end arcs, and signed magnitude 120/169.")
print("Good-reduction counts and the order-16 image certify the infinite-order curve point.")
print("The positive-sign small-angle construction has the same good reductions at 64 parameter choices.")
