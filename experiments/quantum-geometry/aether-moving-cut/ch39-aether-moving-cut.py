from fractions import Fraction as Q
from math import hypot, isqrt, sqrt

from threshold_convexity import certify_threshold_convexity


RESOLUTION = 10**12
TENSOR_MASS = Q(3, 5)
LOWER_MOMENTUM = Q(381, 100)
UPPER_MOMENTUM = Q(191, 50)


def sqrt_bounds(value):
    scaled_square = value.numerator * RESOLUTION**2 // value.denominator
    lower = isqrt(scaled_square)
    return Q(lower, RESOLUTION), Q(lower + 1, RESOLUTION)


def energy_bounds(radius, heavy):
    offset = radius**2 - Q(13, 16)
    gap_lower, gap_upper = sqrt_bounds(offset**2 + 36)
    middle = Q(5, 2) + offset / 2
    lower, upper = (gap_lower, gap_upper) if heavy else (-gap_upper, -gap_lower)
    return sqrt_bounds(middle + lower / 4)[0], sqrt_bounds(middle + upper / 4)[1]


def certify_threshold_bracket():
    # Both energies are increasing in radius. The heavy line uses the left
    # endpoint of each cell and the light line uses its right endpoint.
    momentum = LOWER_MOMENTUM
    count = 3810
    tensor_upper = sqrt_bounds(momentum**2 + TENSOR_MASS**2)[1]
    for cell in range(count):
        left = momentum * Q(cell, count)
        right = momentum * Q(cell + 1, count)
        sum_lower = energy_bounds(left, True)[0] + energy_bounds(momentum - right, False)[0]
        assert sum_lower > tensor_upper

    momentum = UPPER_MOMENTUM
    heavy_radius = Q(49, 25)
    sum_upper = energy_bounds(heavy_radius, True)[1] + energy_bounds(momentum - heavy_radius, False)[1]
    assert sum_upper < sqrt_bounds(momentum**2 + TENSOR_MASS**2)[0]


def certify_nonzero_mixed_factor():
    # The heavy velocity at p=5/4 is smaller than the light velocity at
    # q=K-5/4 over the whole certified crossing interval.
    heavy_radius = Q(5, 4)
    light_lower = LOWER_MOMENTUM - heavy_radius
    light_upper = UPPER_MOMENTUM - heavy_radius
    heavy_velocity_upper = Q(3, 4) * heavy_radius / energy_bounds(heavy_radius, True)[0]
    offset = light_upper**2 - Q(13, 16)
    gap_lower, gap_upper = sqrt_bounds(offset**2 + 36)
    light_gradient_lower = Q(1, 2) - offset / (4 * gap_lower)
    light_velocity_lower = light_lower * light_gradient_lower / energy_bounds(light_upper, False)[1]
    assert heavy_velocity_upper < light_velocity_lower

    # The unique stationary split has p>5/4 and q<K-5/4. The increasing
    # eigenvector ratio u(q) stays below three times the physical lower bound.
    assert (gap_upper + offset) / 6 < Q(18, 7)


def energy_and_velocity(radius, sign):
    offset = radius**2 - 13 / 16
    gap = hypot(offset, 6)
    energy = sqrt(2.5 + offset / 2 + sign * gap / 4)
    return energy, radius * (0.5 + sign * offset / (4 * gap)) / energy


def threshold_gap(momentum):
    lower, upper = 0.0, momentum
    for _ in range(52):
        radius = (lower + upper) / 2
        if energy_and_velocity(radius, 1)[1] < energy_and_velocity(momentum - radius, -1)[1]:
            lower = radius
        else:
            upper = radius
    radius = (lower + upper) / 2
    energy = energy_and_velocity(radius, 1)[0] + energy_and_velocity(momentum - radius, -1)[0]
    return energy - hypot(momentum, float(TENSOR_MASS)), radius


def main():
    certify_threshold_convexity()
    certify_threshold_bracket()
    certify_nonzero_mixed_factor()
    lower, upper = float(LOWER_MOMENTUM), float(UPPER_MOMENTUM)
    for _ in range(45):
        midpoint = (lower + upper) / 2
        if threshold_gap(midpoint)[0] > 0:
            lower = midpoint
        else:
            upper = midpoint
    momentum = (lower + upper) / 2
    heavy_radius = threshold_gap(momentum)[1]
    print("Certified 3.81 < K_* < 3.82 with a nonzero mixed gradient factor.")
    print(f"Approximate K_* = {momentum:.10f}, heavy momentum = {heavy_radius:.10f}.")


if __name__ == "__main__":
    main()
