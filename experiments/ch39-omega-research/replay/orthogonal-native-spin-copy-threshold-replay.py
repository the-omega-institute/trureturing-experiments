from fractions import Fraction as Q
from itertools import product


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(factor, value):
    return factor * value[0], factor * value[1]


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c


def upper(polarization, epsilon):
    return (1 - epsilon) * polarization**2 + epsilon


def product_or_duplicated_pair(polarization, moment):
    return ((1 + 2 * polarization + moment) / 4,
            (1 - moment) / 4,
            (1 - moment) / 4,
            (1 - 2 * polarization + moment) / 4)


def edge_distributions(low, high, epsilon, pivot):
    low_top = upper(low, epsilon)
    high_top = upper(high, epsilon)
    balanced = (1 - epsilon) * low * high - epsilon
    if low_top >= high**2:
        assert pivot == high
        return [(Q(1), low, high**2)], [(Q(1), high, high**2)], high / low
    if balanced <= low_top:
        assert pivot**2 == low_top
        return [(Q(1), low, low_top)], [(Q(1), pivot, low_top)], pivot / low
    assert pivot**2 == balanced
    high_weight = (balanced - low_top) / (high_top - low_top)
    return ([(1 - high_weight, low, low_top), (high_weight, high, high_top)],
            [(Q(1), pivot, balanced)],
            (1 - epsilon) * (low + high) / (2 * pivot))


def moments(distribution):
    return (sum(weight * polarization for weight, polarization, _ in distribution),
            sum(weight * moment for weight, _, moment in distribution))


def check_witness(low, high, epsilon, pivot, ratio):
    lower, upper_edge, threshold = edge_distributions(low, high, epsilon, pivot)
    lower_p, lower_t = moments(lower)
    upper_p, upper_t = moments(upper_edge)
    assert upper_p / lower_p == threshold >= ratio > 1 and lower_t == upper_t
    for weight, p, t in lower + upper_edge:
        assert 0 <= weight <= 1 and low <= p <= high and p**2 <= t <= upper(p, epsilon)
        pair = product_or_duplicated_pair(p, t)
        assert min(pair) >= 0 and sum(pair) == 1
        assert pair[0] - pair[3] == p and pair[0] + pair[3] - pair[1] - pair[2] == t
    mix = (ratio - 1) / (threshold - 1)
    upper_p = mix * upper_p + (1 - mix) * lower_p
    upper_t = mix * upper_t + (1 - mix) * lower_t
    # Both overlaps have modulus in [1/2,1]. Their imaginary parts are opposite.
    lower_v = Q(1, 2), Q(-1, 2)
    upper_v = -1 / (2 * ratio), Q(1, 2)
    mu = scale(Q(1, 2), add(lower_v, upper_v))
    nu = scale(Q(1, 2), add(scale(lower_p, lower_v), scale(upper_p, upper_v)))
    xi = scale(Q(1, 2), add(scale(lower_t, lower_v), scale(upper_t, upper_v)))
    assert mu[1] == nu[0] == xi[1] == 0

    # The 24 Hurwitz units yield these projected (real,i) coefficients.
    # Repeated coefficient pairs give identical conditional overlaps.
    coefficients = {(Q(0), Q(0)), (Q(1), Q(0)), (Q(-1), Q(0)),
                    (Q(0), Q(1)), (Q(0), Q(-1))}
    coefficients.update(product((Q(-1, 2), Q(1, 2)), repeat=2))
    checked = 0
    for (a, b), (c, d) in product(coefficients, repeat=2):
        gain = add(add(scale(a * c, mu), multiply((Q(0), a * d + b * c), nu)),
                   scale(-b * d, xi))
        assert gain[1] == 0
        for x, y in [(Q(0), Q(1)), (Q(3, 5), Q(4, 5))]:
            for weight in (0, 1, 0, -1):
                path_bias = ((x + weight) / 4, Q(0)) if weight else (Q(0), y / 4)
                conjugate_bias = path_bias[0], -path_bias[1]
                program_mass = (1 + weight * x) / 4
                for sign in (-1, 1):
                    prob = (program_mass + sign * multiply(path_bias, gain)[0]) / 2
                    twin = (program_mass + sign * multiply(conjugate_bias, gain)[0]) / 2
                    assert prob == twin and prob >= 0
                    checked += 1
    return checked


def verify_optimum(low, high, epsilon, pivot):
    lower, _, threshold = edge_distributions(low, high, epsilon, pivot)
    low_top = upper(low, epsilon)
    constant = low_top >= high**2
    intercept = pivot**2
    minimum = 1 / high if constant else 2 * pivot
    maximum = 1 / low if constant else max(
        (intercept + upper(p, epsilon)) / p for p in (low, high))
    assert maximum / minimum == threshold
    for step in range(41):
        p = low + (high - low) * step / 40
        for weight in (Q(0), Q(1, 2), Q(1)):
            t = (1 - weight) * p**2 + weight * upper(p, epsilon)
            value = 1 / p if constant else (intercept + t) / p
            assert minimum <= value <= maximum
    assert moments(lower)[0] > 0


def main():
    cases = (
        (Q(1, 5), Q(4, 5), Q(0), Q(2, 5)),
        (Q(1, 5), Q(4, 5), Q(31, 1856), Q(3, 8)),
        (Q(1, 3), Q(43, 63), Q(11, 200), Q(2, 5)),
        (Q(1, 3), Q(2, 3), Q(5, 32), Q(1, 2)),
        (Q(1, 3), Q(2, 3), Q(3, 8), Q(2, 3)),
        (Q(1, 3), Q(2, 3), Q(1), Q(2, 3)),
    )
    checks = 0
    for low, high, epsilon, pivot in cases:
        verify_optimum(low, high, epsilon, pivot)
        _, _, threshold = edge_distributions(low, high, epsilon, pivot)
        for ratio in (threshold, (1 + threshold) / 2):
            checks += check_witness(low, high, epsilon, pivot, ratio)
    print(f'PASS: three threshold branches and {checks} exact native-word '
          'joint outcome equalities at and beyond the threshold.')


if __name__ == '__main__':
    main()
