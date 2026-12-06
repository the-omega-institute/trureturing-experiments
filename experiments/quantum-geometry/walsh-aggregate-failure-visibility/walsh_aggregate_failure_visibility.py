"""Certify the aggregate visibility tradeoff and strict two-attempt separation."""

from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path


def product_bounds(*terms):
    return prod(low for low, _ in terms), prod(high for _, high in terms)


def sum_bounds(*terms):
    return sum(low for low, _ in terms), sum(high for _, high in terms)


def ratio_bounds(numerator, denominator):
    assert 0 < denominator[0]
    return numerator[0] / denominator[1], numerator[1] / denominator[0]


def success_multiplier(x, clock):
    gaussian = clock["Gaussian"]
    rho = clock["hermitian"](Q(4, 7), gaussian(), Q(3, 7))
    a0, a1 = (
        clock["adjoint"](clock["shear"](gaussian(-z, -x)))
        for z in (Q(-1, 2), Q(1, 2))
    )
    cross = clock["multiply"](clock["multiply"](a0, rho), clock["adjoint"](a1))
    weight = Q(4, 7) * (2 + x**2)
    multiplier = (cross[0][0] + cross[1][1]).scale(1 / weight)
    assert multiplier == gaussian(x**2 + Q(3, 2), -x).scale(1 / (x**2 + 2))
    return multiplier


def verify_two_attempts(p, mu, nu, retained, walsh):
    q = 1 - p[1], 1 - p[0]
    weights = product_bounds((2, 2), p, q), product_bounds(q, q)
    a = product_bounds((mu, mu), nu), product_bounds(nu, nu)
    coefficients = tuple(product_bounds(weight, factor) for weight, factor in zip(weights, a))
    failure_mass = 1 - p[1]**2, 1 - p[0]**2
    eta, k = Q(2, 3), Q(1, 4)
    assert k == (1 - eta) / (2 - eta)

    def visibility_numerator(profile):
        return sum_bounds(*(
            product_bounds(coefficient, overlap)
            for coefficient, overlap in zip(coefficients, profile)
        ))

    def capacity(profile):
        conclusive_factors = ((1 - high**2, 1 - low**2) for low, high in profile)
        return sum_bounds(*(
            product_bounds(weight, conclusive)
            for weight, conclusive in zip(weights, conclusive_factors)
        ))

    t = Q(3, 4)
    product_profile = ((t, t), (t**2, t**2))
    required_numerator = visibility_numerator(product_profile)
    floor = ratio_bounds(required_numerator, failure_mass)
    assert Q(487, 10000) < floor[0] < floor[1] < Q(489, 10000)
    best_independent = capacity(product_profile)
    assert Q(2477, 10000) < best_independent[0] < best_independent[1] < Q(2479, 10000) < k

    # The unconstrained coefficient is floor numerator / sum(w_m a_m²).
    squared_norm = sum_bounds(*(
        product_bounds(coefficient, factor)
        for coefficient, factor in zip(coefficients, a)
    ))
    multiplier = ratio_bounds(required_numerator, squared_norm)
    best_profile = tuple(product_bounds(multiplier, factor) for factor in a)
    assert all(0 < low <= high < 1 for low, high in best_profile)
    best_joint = capacity(best_profile)
    assert k < Q(267, 1000) < best_joint[0] < best_joint[1] < Q(2672, 10000)

    # An independent rational witness avoids relying on the optimizer's
    # computed loss to certify the whitening transition.
    witness = ((Q(77, 100),) * 2, (Q(11, 100),) * 2)
    assert visibility_numerator(witness)[0] > required_numerator[1]
    conclusive_lower = capacity(witness)[0]
    assert conclusive_lower > k
    retained["verify_whitening"](walsh, conclusive_lower, k / conclusive_lower, eta)
    print("Two attempts at the same aggregate floor:")
    print("  independent joint < 1/4 < pattern-dependent joint")
    print("  rational witness gives all eight exact targets")

    # For the floor produced by (1, 1/2), the multiplier 1/(2a_2)
    # saturates only coordinate one and satisfies the visibility equality.
    saturated_multiplier = ratio_bounds((Q(1, 2), Q(1, 2)), a[1])
    assert product_bounds(saturated_multiplier, a[0])[0] > 1
    second = product_bounds(saturated_multiplier, a[1])
    assert 0 < second[0] <= Q(1, 2) <= second[1] < 1
    capped_floor = ratio_bounds(
        visibility_numerator(((Q(1), Q(1)), (Q(1, 2), Q(1, 2)))),
        failure_mass,
    )
    assert floor[1] < capped_floor[0] < capped_floor[1]
    print("The second floor certifies a saturated first overlap.")


def main():
    parent = Path(__file__).resolve().parent.parent
    clock = run_path(str(parent / "null-holonomy-clock/ch39-null-holonomy-clock.py"))
    retained = run_path(str(parent / "walsh-retained-clock-failure/walsh_retained_clock_failure.py"))
    collective = run_path(str(parent / "walsh-collective-clock-failure/walsh_collective_clock_failure.py"))
    visible = run_path(str(parent / "walsh-failure-visibility/walsh_failure_visibility.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))

    p, overlap_squared = collective["midpoint_parameters"](clock, retained)
    nu = visible["visibility_bounds"](clock, retained, retained["sqrt_bounds"](overlap_squared))
    mu = success_multiplier(Q(0), clock)
    assert mu == clock["Gaussian"](Q(3, 4))
    assert success_multiplier(Q(1), clock) == clock["Gaussian"](Q(5, 6), Q(-1, 3))
    verify_two_attempts(p, mu.real, nu, retained, walsh)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
