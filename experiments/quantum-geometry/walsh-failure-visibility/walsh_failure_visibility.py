"""Certify the failure-visibility tradeoff at the commuting shear midpoint."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def visibility_bounds(clock, retained, c):
    gaussian = clock["Gaussian"]
    spin_reflection = clock["hermitian"](Q(1), gaussian(), Q(-1))
    rho = clock["hermitian"](Q(4, 7), gaussian(), Q(3, 7))
    grams = []
    for z in (Q(-1, 2), Q(1, 2)):
        transport = clock["adjoint"](clock["shear"](gaussian(-z)))
        grams.append(clock["multiply"](clock["adjoint"](transport), transport))
    assert grams[1] == clock["congruence"](spin_reflection, grams[0])
    assert clock["determinant"](rho) == gaussian(Q(12, 49))

    # The bottom eigenprojector is (I-(2G-tr(G)I)/gap)/2.
    gram_difference = grams[0][0][0].real - grams[0][1][1].real
    gap_squared = Q(17, 16)
    assert gram_difference**2 / gap_squared == Q(1, 17)
    # Choose e_1 = Z e_0. The two weights are (7-c)/14,
    # and the cross term is (1-7c)/14.
    c_low, c_high = c
    reflected = (7 * c_low - 1) / (7 - c_low), (7 * c_high - 1) / (7 - c_high)
    sqrt_low, sqrt_high = retained["sqrt_bounds"](Q(17))
    gap_formula = (
        1 - Q(768) / (7 * sqrt_low - 1)**2,
        1 - Q(768) / (7 * sqrt_high - 1)**2,
    )
    assert 0 < reflected[0] < reflected[1] < 1
    assert max(reflected[0]**2, gap_formula[0]) <= min(reflected[1]**2, gap_formula[1])
    return reflected


def check_private_environment():
    # The two Bell vectors have the following unnormalized rational
    # coefficients, with clock rows and private-environment columns.
    first = ((Q(1), Q(0)), (Q(0), Q(1)))
    second = ((Q(1), Q(0)), (Q(0), Q(-1)))
    for vector in (first, second):
        marginal = tuple(
            tuple(sum(a * b for a, b in zip(row, other)) / 2 for other in vector)
            for row in vector
        )
        assert marginal == ((Q(1, 2), Q(0)), (Q(0), Q(1, 2)))
    overlap = sum(a * b for row, other in zip(first, second) for a, b in zip(row, other)) / 2
    assert overlap == 0

    # Choose a competitor overlap d and auxiliary overlap r/d that
    # preserve the Gram matrix of the pure accessible witness.
    purified = (Q(4, 5), Q(0), Q(0), Q(3, 5))
    assert sum(entry**2 for entry in purified) == 1
    assert purified[0]**2 + purified[1]**2 == Q(16, 25)
    d, desired = purified[0], Q(1, 6)
    auxiliary_overlap = Q(5, 24)
    auxiliary_remaining_squared = 1 - auxiliary_overlap**2
    assert 0 < auxiliary_remaining_squared < 1
    assert d * auxiliary_overlap == desired
    assert 1 - d**2 < 1 - desired**2


def midpoint_fixture(p, c, retained, collective, walsh):
    eta, k = Q(2, 3), Q(1, 4)
    assert k == (1 - eta) / (2 - eta)
    for label, overlap, joint_once, side_once in (
        ("square root", c, True, False),
        ("zero floor", (Q(0), Q(0)), True, True),
        ("one sixth", (Q(1, 6), Q(1, 6)), True, True),
        ("maximal floor", (Q(1), Q(1)), False, False),
    ):
        for expected, power in ((joint_once, 2), (side_once, 1)):
            low = (1 - p[1]) * (1 - overlap[1]**power)
            high = (1 - p[0]) * (1 - overlap[0]**power)
            if expected:
                assert k <= low <= high
                retained["verify_whitening"](walsh, low, k / low, eta)
            else:
                assert 0 <= low <= high < k
        print(f"{label}: one-attempt deterministic joint={joint_once}, side first={side_once}")

    # Replay the collective capacity for the original square root and
    # the redesigned failure pair at the intermediate visibility floor.
    for c_squared in (Q(1, 17), Q(1, 36)):
        failure_sector = collective["certify_word"](Q(1), Q(1), c_squared, retained["sqrt_bounds"])
        root_low, root_high = retained["sqrt_bounds"](c_squared)
        assert max(failure_sector[0], 2 * root_low) <= min(failure_sector[1], 2 * root_high)
        grouped = collective["grouped_inconclusive"](2, p, c_squared, retained["sqrt_bounds"])
        certified, _ = collective["certified_inconclusive"](2, p, c_squared, retained["sqrt_bounds"])
        assert max(grouped[0], certified[0]) <= min(grouped[1], certified[1])
        capacity_lower = 1 - min(grouped[1], certified[1])
        assert capacity_lower > k
        retained["verify_whitening"](walsh, capacity_lower, k / capacity_lower, eta)


def main():
    parent = Path(__file__).resolve().parent.parent
    clock = run_path(str(parent / "null-holonomy-clock/ch39-null-holonomy-clock.py"))
    retained = run_path(str(parent / "walsh-retained-clock-failure/walsh_retained_clock_failure.py"))
    collective = run_path(str(parent / "walsh-collective-clock-failure/walsh_collective_clock_failure.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    p, overlap_squared = collective["midpoint_parameters"](clock, retained)
    c = retained["sqrt_bounds"](overlap_squared)
    nu = visibility_bounds(clock, retained, c)
    assert Q(1, 10) < nu[0] < nu[1] < Q(11, 100)
    print("Midpoint maximum visibility is between 1/10 and 11/100.")
    check_private_environment()
    midpoint_fixture(p, c, retained, collective, walsh)
    print("Certified the conditional visibility and all eight feasible target rows.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
