"""Replay strict massive phase gaps and sharp small-momentum examples."""

from fractions import Fraction as F
from itertools import product


QUARTER_TURN_SQUARE_SINES = (F(0), F(1, 2), F(1), F(1, 2))


def phase_cosine(momentum, weights, mass=F(0)):
    sine_square = sum(
        weight * QUARTER_TURN_SQUARE_SINES[component % 4]
        for component, weight in zip(momentum, weights)
    )
    return 1 - 2 * (sine_square + mass)


def contraction_squared(mass, weight_sum):
    margin = 1 - mass - weight_sum
    return 1 - 4 * margin * mass / (margin + mass)


def check_great_circle_projections():
    momenta = tuple(product(range(4), repeat=3))
    weights = (F(1, 4),) * 3
    mass = F(1, 16)
    bound = contraction_squared(mass, sum(weights))
    assert bound == F(13, 16)
    checked = 0
    for incoming, output in product(momenta, momenta[1:]):
        recoil = tuple(q - p for p, q in zip(incoming, output))
        endpoint_dot = phase_cosine(output, weights)
        incoming_dot = phase_cosine(incoming, weights, mass)
        recoil_dot = phase_cosine(recoil, weights, mass)
        gram = 1 - endpoint_dot ** 2
        assert gram > 0
        projection = (
            incoming_dot ** 2 - 2 * endpoint_dot * incoming_dot * recoil_dot
            + recoil_dot ** 2
        ) / gram
        assert 0 <= projection <= bound
        # Replacing the second endpoint by its antipode keeps the plane.
        antipodal_projection = (
            incoming_dot ** 2 - 2 * (-endpoint_dot) * incoming_dot * (-recoil_dot)
            + (-recoil_dot) ** 2
        ) / gram
        assert antipodal_projection == projection
        checked += 1
    assert checked == 4032
    print(f"Rational projection bounds checked on {checked} nonzero-output triads")


def phase_distance_in_pi_units(phase):
    representative = phase % 2
    return min(representative, 2 - representative)


def check_signed_phases():
    weights = (F(1, 8), F(1, 16), F(1, 16))
    mass, margin = F(1, 4), F(1, 2)
    incoming = (0, 0, 0)
    output = (2, 2, 2)
    phase_from_cosine = {F(1, 2): F(1, 3), F(0): F(1, 2)}
    first = phase_from_cosine[phase_cosine(incoming, weights, mass)]
    second = phase_from_cosine[phase_cosine(output, weights, mass)]
    tensor = phase_from_cosine[phase_cosine(output, weights)]
    assert (first, second, tensor) == (F(1, 3), F(1, 2), F(1, 3))
    assert mass + margin + sum(weights) == 1
    bound = contraction_squared(mass, sum(weights))
    assert bound == F(1, 3)
    assert ((first - second) / tensor) ** 2 == F(1, 4) < bound
    assert ((first + second - 1) / (1 - tensor)) ** 2 == F(1, 16) < bound

    distances = {True: set(), False: set()}
    for first_sign, second_sign, tensor_sign in product((-1, 1), repeat=3):
        phase = first_sign * first + second_sign * second + tensor_sign * tensor
        equal_scalar_signs = first_sign == second_sign
        distance = phase_distance_in_pi_units(phase)
        scale = 1 - tensor if equal_scalar_signs else tensor
        # ν exceeds 1/2, so scale/2 is a stronger lower bound in this fixture.
        assert bound > F(1, 4) and distance >= scale / 2
        distances[equal_scalar_signs].add(distance)
    assert distances[False] == {F(1, 6), F(1, 2)}
    assert distances[True] == {F(1, 2), F(5, 6)}
    print("Exact gap distances / π are {1/6, 1/2} (mixed) and {1/2, 5/6} (equal)")


def check_asymmetric_speed():
    mass, margin, weight_sum = F(1, 10), F(1, 5), F(7, 10)
    endpoint_zero_root, endpoint_one_root = F(3, 10), F(2, 5)
    assert endpoint_zero_root ** 2 == mass * (1 - mass)
    assert endpoint_one_root ** 2 == margin * (1 - margin)
    optimal_mean = endpoint_zero_root / (endpoint_zero_root + endpoint_one_root)
    assert optimal_mean == F(3, 7)
    shell = mass + weight_sum * optimal_mean
    speed_squared = weight_sum * optimal_mean * (1 - optimal_mean) / (shell * (1 - shell))
    reciprocal = weight_sum + (endpoint_zero_root + endpoint_one_root) ** 2 / weight_sum
    assert speed_squared == 1 / reciprocal == F(5, 7)
    bound = contraction_squared(mass, weight_sum)
    assert bound == F(11, 15) and bound - speed_squared == F(2, 105)
    print("Asymmetric squared speed 5/7 is strictly below the contraction square 11/15")


def check_symmetric_sharpness():
    mass, margin, weight_sum = F(1, 8), F(1, 8), F(3, 4)
    assert mass + margin + weight_sum == 1
    bound = contraction_squared(mass, weight_sum)
    assert bound == weight_sum
    previous_lower = F(0)
    for inverse_tangent in (2, 4, 16, 64, 256, 2048):
        tangent = F(1, inverse_tangent)
        # For k=2 arctan(tangent), the inverse-sine arguments have these squares.
        numerator_argument_squared = (2 * weight_sum * tangent / (1 + tangent ** 2)) ** 2
        denominator_argument_squared = weight_sum * tangent ** 2 / (1 + tangent ** 2)
        ratio_center = numerator_argument_squared / (4 * denominator_argument_squared)
        lower = ratio_center * (1 - denominator_argument_squared)
        upper = ratio_center / (1 - numerator_argument_squared)
        assert previous_lower < lower < bound
        assert lower <= upper
        previous_lower = lower
    error = F(1, 10 ** 6)
    assert bound - error < lower <= upper < bound + error
    print("Rational interval at tangent 1/2048 lies within 1/1000000 of 3/4")


if __name__ == "__main__":
    check_great_circle_projections()
    check_signed_phases()
    check_asymmetric_speed()
    check_symmetric_sharpness()
    print("Massive cubic gap replay passed")
