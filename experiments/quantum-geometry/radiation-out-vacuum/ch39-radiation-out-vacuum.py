#!/usr/bin/env python3
"""Replay the sixth- and eighth-order radiation out-vacuum coefficients with rational arithmetic."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import prod


class Polynomial:
    """A polynomial in r = (ma / omega)^2 with exact rational coefficients."""

    def __init__(self, *coefficients):
        self.coefficients = tuple(map(Fraction, coefficients))

    def __add__(self, other):
        if not isinstance(other, Polynomial):
            other = Polynomial(other)
        left, right = self.coefficients, other.coefficients
        length = max(len(left), len(right))
        left += (0,) * (length - len(left))
        right += (0,) * (length - len(right))
        return Polynomial(*(a + b for a, b in zip(left, right)))

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(*(-value for value in self.coefficients))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Polynomial):
            other = Polynomial(other)
        left, right = self.coefficients, other.coefficients
        result = [Fraction(0)] * (len(left) + len(right) - 1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                result[i + j] += a * b
        return Polynomial(*result)

    __rmul__ = __mul__

    def derivative(self):
        return Polynomial(*(j * value for j, value in enumerate(self.coefficients) if j), 0)


R = Polynomial(0, 1)


def derivative_at_order(order, polynomial):
    """Apply eta d/d eta to d^order times a polynomial, with d = 1/(eta omega)."""
    return 2 * R * (1 - R) * polynomial.derivative() - order * (1 + R) * polynomial


def frequency_coefficients():
    """Return W/omega coefficients at orders two and four, and log-W slope terms."""
    half = Fraction(1, 2)
    quarter = Fraction(1, 4)
    # E(W)/omega^2 = (W/omega)^2 - 1 + d^2 * (eta B' / 2 - B / 2 - B^2 / 4).
    # Here B = eta W'/W, and eta omega'/omega = R.
    q2 = -half * (half * derivative_at_order(0, R) - half * R - quarter * R * R)
    b2 = derivative_at_order(2, q2)
    q4 = -half * (q2 * q2 + half * (derivative_at_order(2, b2) - (1 + R) * b2))
    b4 = derivative_at_order(4, q4 - half * q2 * q2)
    return q2, q4, b2, b4


def energy_sixth_order(xi):
    """Return the d^6 coefficient of the mode energy bracket divided by omega."""
    q2, q4, b2, b4 = frequency_coefficients()
    half = Fraction(1, 2)
    alpha = 6 * xi - 1
    # The bracket is (W + omega^2 / W)/2
    # plus (B^2 / 8 - alpha * (B + 1) / 2) / (eta^2 W).
    polynomial_zero = Fraction(1, 8) * R * R - half * alpha * (1 + R)
    slope = Fraction(1, 4) * R - half * alpha
    polynomial_two = slope * b2
    polynomial_four = slope * b4 + Fraction(1, 8) * b2 * b2
    return (q2 * q4 - half * q2 * q2 * q2 + polynomial_four
            - q2 * polynomial_two + (q2 * q2 - q4) * polynomial_zero)


def radial_moment(n):
    """Integrate X^2 (1 + X^2)^(-5/2-n) on X >= 0."""
    return Fraction(1, 3) * prod(Fraction(2 * j, 2 * j + 3) for j in range(1, n + 1))


def integrated_coefficient(xi):
    """Coefficient of hbar H^6 / (pi^2 m^2) in the proper energy density."""
    coefficients = energy_sixth_order(xi).coefficients
    # Spherical integration and the half-energy convention contribute 1/4.
    return sum(value * radial_moment(j) for j, value in enumerate(coefficients)) / 4


def multiply(left, right, order):
    return [sum(left[j] * right[n - j] for j in range(n + 1)) for n in range(order + 1)]


def reciprocal(series, order):
    answer = [Fraction(1)]
    for n in range(1, order + 1):
        answer.append(-sum(series[j] * answer[n - j] for j in range(1, n + 1)))
    return answer


def frequency(order):
    freq = [Polynomial(1)] + [Polynomial(0)] * order
    for n in range(1, order + 1):
        derivative = [derivative_at_order(2 * j, freq[j]) for j in range(n)]
        log_slope = multiply(derivative, reciprocal(freq, n - 1), n - 1)
        log_slope[0] += R
        slope_squared = multiply(log_slope, log_slope, n - 1)
        second_derivative = derivative_at_order(2 * n - 2, log_slope[n - 1])
        shift = (second_derivative - log_slope[n - 1]) * Fraction(1, 2) - slope_squared[n - 1] * Fraction(1, 4)
        freq[n] = -(multiply(freq, freq, n)[n] + shift) * Fraction(1, 2)
    return freq


def mode_energy_coefficient(xi, order):
    freq = frequency(order)
    inverse = reciprocal(freq, order)
    derivative = [derivative_at_order(2 * j, freq[j]) for j in range(order)]
    log_slope = multiply(derivative, inverse, order - 1)
    log_slope[0] += R
    slope_squared = multiply(log_slope, log_slope, order - 1)
    innovation = [
        square * Fraction(1, 8) - (slope + (j == 0)) * (6 * xi - 1) * Fraction(1, 2)
        for j, (slope, square) in enumerate(zip(log_slope, slope_squared))
    ]
    return (freq[order] + inverse[order]) * Fraction(1, 2) + multiply(innovation, inverse, order - 1)[-1]


def higher_order_coefficient(xi, order):
    """Integrate the coefficient of (eta * omega)^(-2 * order)."""
    base_moment = Fraction(1, 3) * prod(
        Fraction(2 * j - 6, 2 * j - 3) for j in range(4, order + 1))
    moment = base_moment
    integral = 0
    for k, value in enumerate(mode_energy_coefficient(xi, order).coefficients):
        if k:
            numerator = 2 * order - 6 + 2 * k
            moment *= Fraction(numerator, numerator + 3)
        integral += value * moment
    return integral / 4


def check_paired_cancellation():
    xi = Fraction(47, 200)
    slope = 2 * (6 * xi - 1)
    for endpoint in (Fraction(2), Fraction(10, 3)):
        scaled = slope * endpoint
        assert scaled - 1 > Fraction(3, 2) * abs(2 - scaled)
    y, gap = Fraction(1, 10), 1 - slope
    assert 15 * y**2 - 6 * gap * y - gap**2 > 0
    assert 30 * y - 6 * gap > 0
    expected_tenth = Fraction(56459, 3696) - Fraction(3585, 56) * xi
    assert higher_order_coefficient(xi, 5) == expected_tenth
    assert higher_order_coefficient(Fraction(1), 5) - higher_order_coefficient(
        Fraction(0), 5) == -Fraction(3585, 56)
    threshold_scale = Fraction(262592, 148617)
    amplitude = Fraction(97946816, 546167475)
    stencil = ((1, 1), (2, -2), (3, 1))
    base = [(Fraction(x), c, xi) for x, c in stencil]
    pairs = [(threshold_scale * x, sign,
              Fraction(1, 4) + sign * amplitude * shape / 48)
             for x, shape in stencil for sign in (1, -1)]
    species = base + pairs

    def coefficient(j):
        return sum(c * (4 / x)**j * higher_order_coefficient(coupling, j + 2)
                   for x, c, coupling in species)

    assert all(sum(c * x**power for x, c, _ in species) == 0 for power in (0, 1))
    for power in (0, 1):
        for degree in (1, 2):
            assert sum(c * x**power * coupling**degree for x, c, coupling in pairs) == 0
    assert coefficient(1) == coefficient(2) == 0
    assert coefficient(3) == Fraction(3057766711105, 419273293824)
    print("Paired list cancels sixth and eighth orders and retains positive tenth order")


def check_positive_stencil_moments():
    xi = Fraction(47, 200)
    slopes = tuple(higher_order_coefficient(Fraction(1), j + 2)
                   - higher_order_coefficient(Fraction(0), j + 2) for j in range(1, 5))
    assert slopes[-1] == Fraction(46208, 11)
    assert higher_order_coefficient(Fraction(0), 6) == -Fraction(20178681, 20020)
    first, second, third, fourth = (
        -higher_order_coefficient(xi, j + 2) / slope for j, slope in enumerate(slopes, 1))
    determinant = second * fourth - third**2
    assert determinant == -Fraction(754370287696589, 602649388573360128000)
    assert determinant < 0

    first_node = Fraction(1, 4)
    second_node = (third - first_node * second) / (second - first_node * first)
    second_weight = (second - first_node * first) / (second_node - first_node)
    first_weight = first - second_weight
    assert 0 < first_node < second_node and first_weight > 0 and second_weight > 0
    nodes = ((first_node, first_weight), (second_node, second_weight))
    assert tuple(sum(weight * node**j for node, weight in nodes) for j in range(3)) == (
        first, second, third)
    residual = sum(weight * node**3 for node, weight in nodes) - fourth
    fourth_inverse_moment = 1 - Fraction(2, 2**4) + Fraction(1, 3**4)
    coefficient = 4**4 * fourth_inverse_moment * slopes[-1] * residual
    assert coefficient == Fraction(22421312230114227005, 8453828530865718)
    print("Two positive stencils cancel three orders and retain positive twelfth order")


def hankel_determinant(moments):
    first, second, third, fourth, fifth = moments
    return (first * third * fifth + 2 * second * third * fourth
            - first * fourth**2 - second**2 * fifth - third**3)


def check_four_order_scalar_cut(first, second, small_node, large_node):
    small_lower, small_upper = small_node
    large_lower, large_upper = large_node
    scale_lower = 1 / large_upper
    scale_upper = 1 / large_lower
    weight_lower = (second - small_upper * first) / (large_upper - small_lower)
    strength_lower = 24 * weight_lower * scale_lower
    assert Fraction(93, 100) < scale_lower < scale_upper < Fraction(94, 100)
    assert strength_lower > Fraction(36, 100)
    assert 2 * scale_upper < 2 and Fraction(5, 2) < 3 * scale_lower

    slope = Fraction(16, 25)
    gap = 1 - slope
    convex_start = Fraction(1, 4)
    assert 15 * convex_start**2 - 6 * gap * convex_start - gap**2 > 0
    assert 30 * convex_start - 6 * gap > 0
    for endpoint in (Fraction(5, 2), Fraction(4)):
        value = slope * endpoint
        assert value - 1 >= Fraction(3, 2) * abs(2 - value)

    # Lower bound for the base cut and endpoint lower bounds for the stencil.
    assert Fraction(7, 10)**2 < Fraction(1, 2)
    assert Fraction(45, 100)**2 > Fraction(1, 5)
    penalty = 2 * Fraction(72, 100)**2 * Fraction(45, 100)
    base_lower = Fraction(28, 100)**2 * Fraction(7, 10) - penalty
    assert Fraction(375, 1000)**2 > Fraction(14, 100)
    assert Fraction(124, 100)**2 < Fraction(156, 100)
    start = Fraction(106, 100) - 2 * Fraction(14, 100) * Fraction(375, 1000)
    finish = Fraction(156, 100) * Fraction(124, 100) - 2 * Fraction(64, 100) * Fraction(8, 10)
    assert min(start, finish) > Fraction(9, 10)
    assert Fraction(14, 10)**2 < 2
    assert base_lower + strength_lower * Fraction(14, 10) * Fraction(9, 10) > 0


def check_four_order_cancellation():
    xi = Fraction(11, 50)
    intercepts = tuple(higher_order_coefficient(Fraction(0), order) for order in range(3, 8))
    slopes = tuple(higher_order_coefficient(Fraction(1), order) - intercept
                   for order, intercept in enumerate(intercepts, 3))
    assert intercepts[-1] == Fraction(615010141, 6006) and slopes[-1] == -Fraction(425195549, 1001)
    roots = tuple(-intercept / slope for intercept, slope in zip(intercepts, slopes))
    determinant_at_zero = hankel_determinant(roots)
    slope = hankel_determinant(tuple(root - 1 for root in roots)) - determinant_at_zero
    assert slope > 0 and determinant_at_zero + slope * roots[1] < 0

    first, second, third, fourth, fifth = (root - xi for root in roots)
    determinant = first * third - second**2
    assert determinant > 0
    node_sum = (first * fourth - second * third) / determinant
    node_product = (second * fourth - third**2) / determinant
    node_polynomial = lambda z: z**2 - node_sum * z + node_product
    small_node = tuple(Fraction(bound, 10_000) for bound in (46, 47))
    large_node = tuple(Fraction(bound, 10_000) for bound in (10711, 10712))
    assert node_polynomial(small_node[0]) > 0 > node_polynomial(small_node[1])
    assert node_polynomial(large_node[0]) < 0 < node_polynomial(large_node[1])
    assert small_node[1] < second / first < large_node[0]
    assert node_sum * second - node_product * first == third
    assert node_sum * third - node_product * second == fourth
    assert node_sum * fourth - node_product * third > fifth
    check_four_order_scalar_cut(first, second, small_node, large_node)
    print("Two positive stencils cancel four orders with both flat cuts nonnegative")


def eliminate(matrix, right_hand_side):
    """Eliminate rows, returning the determinant and the solution when nonsingular."""
    rows = [list(row) + [value] for row, value in zip(matrix, right_hand_side)]
    determinant = 1
    for column in range(len(rows)):
        pivot = max(range(column, len(rows)), key=lambda row: abs(rows[row][column]))
        if rows[pivot][column] == 0:
            return 0, ()
        if pivot != column:
            rows[pivot], rows[column] = rows[column], rows[pivot]
            determinant = -determinant
        divisor = rows[column][column]
        determinant *= divisor
        rows[column] = [value / divisor for value in rows[column]]
        for row in range(len(rows)):
            if row != column:
                factor = rows[row][column]
                rows[row] = [a - factor * b for a, b in zip(rows[row], rows[column])]
    return determinant, tuple(row[-1] for row in rows)


def translated_moments(nodes, weights, width):
    """Evaluate moments and their exact analytic Jacobian at a fixed width."""
    moments, jacobian = [], []
    for j in range(1, 8):
        factors, derivatives = [], []
        for node in nodes:
            center = 1 / node
            left, right = center - width, center + width
            denominator = width**2 * j * (j + 1) * node**3
            difference = left**(-j) - 2 * center**(-j) + right**(-j)
            factor = difference / denominator
            derivative = (j * (left**(-j - 1) - 2 * center**(-j - 1)
                               + right**(-j - 1)) / (denominator * node**2)
                          - 3 * factor / node)
            factors.append(factor)
            derivatives.append(derivative)
        moments.append(sum(w * f for w, f in zip(weights, factors)))
        jacobian.append([w * d for w, d in zip(weights, derivatives)] + factors)
    return moments, jacobian


def check_translated_cancellation():
    xi = Fraction(23, 100)
    target = []
    for j in range(1, 8):
        intercept = higher_order_coefficient(Fraction(0), j + 2)
        slope = higher_order_coefficient(Fraction(1), j + 2) - intercept
        if j == 6:
            assert (intercept, slope) == (-Fraction(197150392627, 13260),
                                          Fraction(5590902528, 91))
        if j == 7:
            assert (intercept, slope) == (Fraction(255162185210573, 87210),
                                         -Fraction(1024429144423, 85))
        inverse_moment = 1 - Fraction(2, 2**j) + Fraction(1, 3**j)
        target.append(24 * inverse_moment * (-intercept / slope - xi) / (j * (j + 1)))

    def hankel(size, shift=0):
        return [target[i + shift:i + shift + size] for i in range(size)]

    for shift in (0, 1):
        for size in range(1, 4):
            determinant, _ = eliminate(hankel(size, shift), [0] * size)
            assert determinant > 0
    determinant, _ = eliminate(hankel(4), [0] * 4)
    assert determinant < 0
    _, monic = eliminate(hankel(3), [-value for value in target[3:6]])
    lower = -sum(coefficient * value for coefficient, value in zip(monic, target[3:6]))
    assert lower > target[6]

    slope = Fraction(19, 25)
    for endpoint in (Fraction(40, 19), Fraction(15, 4)):
        value = slope * endpoint
        assert value - 1 >= Fraction(3, 2) * abs(2 - value)
    assert Fraction(224, 1000)**2 > Fraction(1, 20)
    assert Fraction(52, 100)**2 * Fraction(7, 10) > (
        2 * Fraction(48, 100)**2 * Fraction(224, 1000))
    gap, y = 1 - slope, Fraction(1, 5)
    assert 15 * y**2 - 6 * gap * y - gap**2 > 0 and 30 * y - 6 * gap > 0

    with localcontext() as context:
        context.prec = 55

        def decimal(value):
            return Decimal(value.numerator) / Decimal(value.denominator)

        brackets = ((48, 49), (775, 776), (1413, 1414))
        nodes = []
        polynomial = Polynomial(*monic, 1)

        def evaluate(x):
            return sum(decimal(q) * x**j for j, q in enumerate(polynomial.coefficients))

        for left_int, right_int in brackets:
            left, right = Decimal(left_int) / 1000, Decimal(right_int) / 1000
            assert evaluate(left) * evaluate(right) < 0
            while right - left > Decimal("1e-42"):
                middle = (left + right) / 2
                if evaluate(left) * evaluate(middle) <= 0:
                    right = middle
                else:
                    left = middle
            nodes.append((left + right) / 2)
        moments = tuple(decimal(q) for q in target)
        _, weights = eliminate([[node**j for node in nodes] for j in range(3)], moments[:3])
        for width in (Decimal("0.001"), Decimal("0.0005")):
            for _ in range(5):
                current, jacobian = translated_moments(nodes, weights, width)
                errors = [target_value - observed for target_value, observed
                          in zip(moments, current)]
                _, correction = eliminate(jacobian[:6], errors[:6])
                nodes = [node + step for node, step in zip(nodes, correction[:3])]
                weights = [weight + step for weight, step in zip(weights, correction[3:])]
            current, _ = translated_moments(nodes, weights, width)
            assert all(weight > 0 for weight in weights)
            assert 0 < nodes[0] < nodes[1] < nodes[2] < 1 / width
            error = max(abs(a - b) for a, b in zip(current[:6], moments))
            assert error < Decimal("1e-30")
            assert current[6] > decimal(lower) > moments[6]
            print(f"Translated stencils, width {width}, six-moment residual {error:.2g}")


def main():
    for xi in (Fraction(0), Fraction(1, 6), Fraction(211, 882), Fraction(1)):
        sixth = mode_energy_coefficient(xi, 3)
        assert not any((sixth - energy_sixth_order(xi)).coefficients)
        assert integrated_coefficient(xi) == (211 - 882 * xi) / 10080
        result = higher_order_coefficient(xi, 4)
        assert result == -Fraction(191, 480) + xi * Fraction(176, 105)
        print(f"xi={xi}, sixth coefficient {integrated_coefficient(xi)}, eighth {result}")

    matched = ((1, 1), (-2, 2), (1, 3))
    for exponent, expected in ((1, Fraction(4, 3)), (2, Fraction(88, 9))):
        assert sum(c * Fraction(4, x)**exponent for c, x in matched) == expected
    assert -Fraction(191, 480) + Fraction(211, 882) * Fraction(176, 105) == Fraction(4559, 1481760)
    print("The gapped matched example has positive inverse mass moments at both orders")
    check_paired_cancellation()
    check_positive_stencil_moments()
    check_four_order_cancellation()
    check_translated_cancellation()


if __name__ == "__main__":
    main()
