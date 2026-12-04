"""Outward interval computation of the actual transport's first two Cayley terms."""

from dataclasses import dataclass
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

certificate = Path(__file__).with_name("intrinsic-waist-design.py")
spec = spec_from_file_location("waist_design_certificate", certificate)
replay = module_from_spec(spec)
sys.modules[spec.name] = replay
spec.loader.exec_module(replay)

Interval = replay.Interval
Fraction = replay.Fraction
H, R, Q = replay.MERIDIAN, replay.RADIUS, replay.RATIO
ONE, ZERO = Interval.cast(1), Interval.cast(0)


@dataclass(frozen=True)
class Polynomial:
    coefficients: tuple

    @classmethod
    def cast(cls, value):
        if isinstance(value, cls):
            return value
        return cls((Interval.cast(value), ZERO, ZERO, ZERO, ZERO))

    def __add__(self, other):
        other = self.cast(other)
        return Polynomial(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __mul__(self, other):
        other = self.cast(other)
        return Polynomial(tuple(
            sum(self.coefficients[i] * other.coefficients[n - i] for i in range(n + 1))
            for n in range(5)
        ))

    __rmul__ = __mul__

    def __getitem__(self, index):
        return self.coefficients[index]


def power(order, coefficient):
    return Polynomial(tuple(coefficient if i == order else ZERO for i in range(5)))


def odd_sine(a, b):
    return power(1, a) + power(3, b - a * a.square() / 6)


def even_cosine(a, b):
    return Polynomial.cast(1) + power(2, -a.square() / 2) + power(4, a.square().square() / 24 - a * b)


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def cross(a, b):
    ax, ay, az = a
    bx, by, bz = b
    return ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def multiply(vector, scalar):
    return tuple(x * scalar for x in vector)


def angular_algebra(n0, n1):
    product = dot(n0, n1)
    wedge = cross(n0, n1)
    v1, v2, v3 = (tuple(v[i] for v in wedge) for i in (1, 2, 3))
    leading = dot(v1, v1).sqrt()
    # Reflection fixes the base angular coordinate, so v1 is perpendicular to v2.
    sine_cubic = (2 * dot(v1, v3) + dot(v2, v2)) / (2 * leading)
    length_cubic = sine_cubic + leading * leading.square() / 6

    def divide_sine(numerator):
        base = numerator[1] / leading
        first = numerator[2] / leading
        second = (numerator[3] - base * sine_cubic) / leading
        return Polynomial((base, first, second, ZERO, ZERO))

    p0 = tuple(divide_sine(q - product * p) for p, q in zip(n0, n1))
    p1 = tuple(divide_sine(product * q - p) for p, q in zip(n0, n1))
    return product, wedge, leading, length_cubic, p0, p1


def transfer_terms(start, end, angular=None):
    l0, l03, n0 = start
    l1, l13, n1 = end
    if angular is None:
        product, wedge, k, k3, p0, p1 = angular_algebra(n0, n1)
    else:
        product, wedge = dot(n0, n1), cross(n0, n1)
        k, k3, p0 = angular
        p1 = p0
    mean = (l0 + l1) / 2
    phi2 = k * mean
    phi4 = (
        k * (l03 + l13) / 2 + k3 * mean + Q * k * k.square() * mean / 12
        + k * (l1 - l0).square() * mean / (6 * Q)
        - k * (l0 * l0.square() + l0.square() * l1 + l0 * l1.square() + l1 * l1.square()) / 24
    )
    sin_phi = power(2, phi2) + power(4, phi4)
    cos_defect = power(4, -phi2.square() / 2)
    inverse = Polynomial.cast(Fraction(1, 2)) + power(2, -product[2] / 4)

    def move(vector):
        meridian, tangent = vector
        inline = dot(tangent, p0)
        turn = cross(wedge, tangent)
        spherical = add(add(tangent, turn), multiply(cross(wedge, turn), inverse))
        meridian_output = meridian + meridian * cos_defect - inline * sin_phi
        angular_output = add(spherical, multiply(p1, meridian * sin_phi + inline * cos_defect))
        return meridian_output, angular_output
    return move


def rotation_vector(route):
    zero, one = Polynomial.cast(0), Polynomial.cast(1)
    basis = ((one, (zero, zero, zero)), (zero, (zero, one, zero)), (zero, (zero, zero, one)))
    columns = []
    for start in basis:
        vector = start
        for move in route:
            vector = move(vector)
        columns.append((vector[0], vector[1][1], vector[1][2]))
    skew = (
        columns[1][2] - columns[2][1],
        columns[2][0] - columns[0][2],
        columns[0][1] - columns[1][0],
    )
    return multiply(skew, ONE / 2)


def bounds(lo, hi):
    return replay.interval_cover(Fraction(lo), Fraction(hi))


def check():
    c = bounds("1.612565231464", "1.612565231467")
    s = bounds("0.386359355248", "0.386359355251")
    b = replay.aligned_cap(c, s)
    nu = bounds("0.65338161", "0.65338162")
    x = (1 - s.square()).sqrt()
    a, d = x, c * s
    azimuth_a, azimuth_d = s, c * x
    azimuth_cubic_a = s * x.square() / 3
    azimuth_cubic_d = c * c.square() * x * s.square() / 3
    zero, one = Polynomial.cast(0), Polynomial.cast(1)
    n_b = (one, zero, zero)
    n_c = (even_cosine(b, -nu), odd_sine(b, -nu), zero)
    n_a = (even_cosine(azimuth_a, azimuth_cubic_a), zero, odd_sine(azimuth_a, azimuth_cubic_a))
    cosine_d = even_cosine(azimuth_d, azimuth_cubic_d)
    n_d = (cosine_d * n_c[0], cosine_d * n_c[1], odd_sine(azimuth_d, azimuth_cubic_d))
    latitude_cubic_a = -a * s.square() / 6
    latitude_cubic_d = s * x.square() * c * c.square() / 6

    product, _, k, _, heading_a, _ = angular_algebra(n_a, n_d)
    corner_latitude = -R * d * k.square() / (2 * (H + R))
    corner_longitude = -H * (a + d) * d * k / (2 * (H + R))
    toward_d = tuple(q - product * p for p, q in zip(n_a, n_d))
    n_k = add(n_a, multiply(toward_d, power(2, corner_longitude / k)))
    corner = (-d, latitude_cubic_d + corner_latitude, n_k)
    A = (a, latitude_cubic_a, n_a)
    B = (ZERO, ZERO, n_b)
    C = (ZERO, ZERO, n_c)
    D = (-d, latitude_cubic_d, n_d)

    # The signed angular angle from A to K starts at cubic order.
    ak_heading = tuple(Polynomial.cast(p[0]) for p in heading_a)
    angular_ak = ZERO, corner_longitude, ak_heading
    AB = transfer_terms(A, B)
    BA = transfer_terms(B, A)
    BC = transfer_terms(B, C)
    CD = transfer_terms(C, D)
    DA = transfer_terms(D, A)
    AK = transfer_terms(A, corner, angular_ak)
    KD = transfer_terms(corner, D)
    squared_sum = 1 + b.square() + c.square()
    quartic_sum = 1 + b.square().square() + c.square().square()
    axis = multiply((-a - d, b, c * x - s), ONE / squared_sum.sqrt())
    one_axis = rotation_vector((BA, AK, KD, DA, AB))
    two_axis = rotation_vector((BC, CD, DA, AB))
    one_join = dot(one_axis, axis)
    two_joins = dot(two_axis, axis)
    # Calibration: epsilon^2 = linear * gamma^-2 + quadratic * gamma^-4.
    linear = ONE / (4 * squared_sum)
    quadratic = -ONE / (32 * squared_sum) - (quartic_sum / 12 - b * nu) / (8 * squared_sum * squared_sum.square())
    separation = one_join - two_joins
    leading = separation[2] * linear
    quartic = -separation[2] * quadratic - separation[4] * linear.square()
    one_quartic = one_join[4] * linear.square()
    leading_bound = bounds("0.02032509492", "0.02032509496")
    assert leading_bound.low < leading.low <= leading.high < leading_bound.high
    expected_one = bounds("0.0026087133", "0.0026087136")
    assert expected_one.low < one_quartic.low <= one_quartic.high < expected_one.high
    expected_quartic = bounds("0.0013631012", "0.0013631017")
    assert expected_quartic.low < quartic.low <= quartic.high < expected_quartic.high
    difference = bounds("0.00291316702", "0.00291316703") - quartic
    expected_difference = bounds("0.0015500653", "0.0015500660")
    assert expected_difference.low < difference.low <= difference.high < expected_difference.high
    print("Verified the actual transport's quartic coefficient and its gap from the normal readout.")

    leading_axis = multiply(
        (-b * (c * x + s), -(a * s + 2 * d * s - d * c * x), -2 * b * d),
        ONE / (8 * squared_sum),
    )
    leading_from_edges = tuple((one - two)[2] * linear for one, two in zip(one_axis, two_axis))
    for from_edges, from_area in zip(leading_from_edges, leading_axis):
        assert max(from_edges.low, from_area.low) <= min(from_edges.high, from_area.high)
    leading_projection = replay.coefficient(c, b)
    perpendicular = (dot(leading_axis, leading_axis) - leading_projection.square()).sqrt()
    lower = bounds("0.05718985109", "0.05718985112")
    assert lower.low < perpendicular.low <= perpendicular.high < lower.high
    crossover = difference / perpendicular
    expected_crossover = bounds("0.02710385", "0.02710387")
    assert expected_crossover.low < crossover.low <= crossover.high < expected_crossover.high
    print("Verified the sharp leading cone error and its quartic crossover.")



if __name__ == "__main__":
    check()
