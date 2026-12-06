"""Certify the sharp collective whitening thresholds at the commuting midpoint."""

from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from pathlib import Path
from runpy import run_path


def midpoint_parameters(clock, retained):
    gaussian = clock["Gaussian"]
    base = clock["hermitian"](Q(1), gaussian(), Q(3, 4))
    for spin, shear_parameter in enumerate((Q(-1, 2), Q(1, 2))):
        transport = clock["adjoint"](clock["shear"](gaussian(-shear_parameter)))
        carried = clock["congruence"](transport, base)
        assert carried[0][0] + carried[1][1] == gaussian(Q(2))
        for index, sign in enumerate((1, -1)):
            vector = gaussian(Q(1)), gaussian(Q(sign))
            born_weight = clock["quadratic_form"](carried, vector).scale(Q(1, 4))
            assert born_weight == gaussian(Q(3 if spin == index else 1, 4))

    herald, overlap_squared = retained["verify_instrument"](Q(0), clock)
    root_low, root_high = retained["sqrt_bounds"](Q(17))
    p = (9 - root_high) / 7, (9 - root_low) / 7
    p = max(herald[0], p[0]), min(herald[1], p[1])
    assert 0 < p[0] < p[1] < 1
    assert overlap_squared == Q(1, 17)
    return p, overlap_squared


def grouped_cost(a, b, c_squared, sqrt_bounds):
    if b < a * c_squared:
        edge = a * c_squared + b
        return edge, edge
    if a < b * c_squared:
        edge = a + b * c_squared
        return edge, edge
    return tuple(2 * bound for bound in sqrt_bounds(c_squared * a * b))


def grouped_inconclusive(attempts, p, overlap_squared, sqrt_bounds):
    lower, upper = p[0]**attempts, p[1]**attempts
    for failures in range(1, attempts + 1):
        successes = attempts - failures
        pattern_low = p[0]**successes * (1 - p[1])**failures
        pattern_high = p[1]**successes * (1 - p[0])**failures
        c_squared = overlap_squared**failures
        for first_outcomes in range(successes + 1):
            a = Q(3**first_outcomes, 4**successes)
            b = Q(3**(successes - first_outcomes), 4**successes)
            cost_low, cost_high = grouped_cost(a, b, c_squared, sqrt_bounds)
            multiplicity = comb(attempts, failures) * comb(successes, first_outcomes)
            lower += multiplicity * pattern_low * cost_low / 2
            upper += multiplicity * pattern_high * cost_high / 2
    return lower, upper


def certify_word(a, b, c_squared, sqrt_bounds):
    # Squared diagonal entries of the inconclusive Gram block. The
    # conclusive blocks have single diagonal entries 1-t and 1-s.
    t_squared = min(Q(1), max(c_squared**2, c_squared * b / a))
    s_squared = c_squared**2 / t_squared
    assert 0 < t_squared <= 1 and 0 < s_squared <= 1
    assert t_squared * s_squared == c_squared**2

    # Dual positivity certificate: Y is rank one, with diagonal
    # a+mu,b+nu and negative off-diagonal -sqrt((a+mu)(b+nu)).
    # The diagonal upper bounds supply the complementary penalties.
    mu = b * c_squared - a if t_squared == 1 else Q(0)
    nu = a * c_squared - b if s_squared == 1 else Q(0)
    assert mu >= 0 and nu >= 0
    assert mu * (1 - t_squared) == nu * (1 - s_squared) == 0
    assert (a + mu) * t_squared == (b + nu) * c_squared
    assert (a + mu) * (b + nu) > 0

    # For every feasible Gram block, its pairing with Y is nonnegative
    # and therefore a*t+b*s >= 2*C*sqrt((a+mu)(b+nu)) - mu - nu.
    dual_radical = c_squared * (a + mu) * (b + nu)
    dual_lower = 2 * sqrt_bounds(dual_radical)[0] - mu - nu
    primal_upper = a * sqrt_bounds(t_squared)[1] + b * sqrt_bounds(s_squared)[1]
    assert 0 < dual_lower <= primal_upper
    assert primal_upper - dual_lower < Q(1, 10**10)
    return dual_lower, primal_upper, (bool(nu), bool(mu))


def certified_inconclusive(attempts, p, overlap_squared, sqrt_bounds):
    lower, upper = Q(0), Q(0)
    branches = set()
    for flags in product((0, 1), repeat=attempts):
        failures = sum(flags)
        successes = attempts - failures
        pattern_low = p[0]**successes * (1 - p[1])**failures
        pattern_high = p[1]**successes * (1 - p[0])**failures
        if failures == 0:
            lower += pattern_low
            upper += pattern_high
            continue

        for word in product((0, 1), repeat=successes):
            a = prod(Q(1, 4) if index else Q(3, 4) for index in word)
            b = prod(Q(3, 4) if index else Q(1, 4) for index in word)
            cost_low, cost_high, branch = certify_word(a, b, overlap_squared**failures, sqrt_bounds)
            lower += pattern_low * cost_low / 2
            upper += pattern_high * cost_high / 2
            branches.add(branch)
    return (lower, upper), branches


def trial_thresholds(p, overlap_squared, sqrt_bounds):
    c = sqrt_bounds(overlap_squared)
    ranges = {}
    for attempts in range(1, 5):
        grouped = grouped_inconclusive(attempts, p, overlap_squared, sqrt_bounds)
        certified, branches = certified_inconclusive(attempts, p, overlap_squared, sqrt_bounds)
        assert max(grouped[0], certified[0]) <= min(grouped[1], certified[1])
        assert all(high - low < Q(1, 10**10) for low, high in (grouped, certified))
        if attempts <= 3:
            assert branches == {(False, False)}
            factor = sqrt_bounds(Q(3, 4))
            closed = (
                p[0]**attempts + (p[0] * factor[0] + (1 - p[1]) * c[0])**attempts
                - (p[1] * factor[1])**attempts,
                p[1]**attempts + (p[1] * factor[1] + (1 - p[0]) * c[1])**attempts
                - (p[0] * factor[0])**attempts,
            )
            assert max(closed[0], certified[0]) <= min(closed[1], certified[1])
        else:
            assert branches == {(True, False), (False, False), (False, True)}

        joint = tuple(1 - (prob + (1 - prob) * overlap_squared)**attempts for prob in reversed(p))
        first = 1 - min(grouped[1], certified[1]), 1 - max(grouped[0], certified[0])
        repeated = (
            1 - (p[1] + (1 - p[1]) * c[1])**attempts,
            1 - (p[0] + (1 - p[0]) * c[0])**attempts,
        )
        ranges[attempts] = joint, first, repeated
    return ranges


def main():
    parent = Path(__file__).resolve().parent.parent
    clock = run_path(str(parent / "null-holonomy-clock/ch39-null-holonomy-clock.py"))
    retained = run_path(str(parent / "walsh-retained-clock-failure/walsh_retained_clock_failure.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    p, overlap_squared = midpoint_parameters(clock, retained)
    capacities = trial_thresholds(p, overlap_squared, retained["sqrt_bounds"])

    joint, first, repeated = capacities[2]
    assert repeated[1] < first[0] <= first[1] < joint[0]
    print("At two attempts: repeated < collective side first < joint.")
    for eta, needed, counts in (
        (Q(2, 3), Q(1, 4), (1, 2, 2)),
        (Q(2, 7), Q(5, 12), (2, 2, 3)),
        (Q(2, 11), Q(9, 20), (2, 3, 3)),
    ):
        matching_spin = 1 - eta / 2
        assert needed == (matching_spin - Q(1, 2)) / matching_spin
        for protocol, attempts in enumerate(counts):
            witnessed = capacities[attempts][protocol][0]
            previous_upper = capacities[attempts - 1][protocol][1] if attempts > 1 else Q(0)
            assert previous_upper < needed <= witnessed
            retained["verify_whitening"](walsh, witnessed, needed / witnessed, eta)
        print(f"eta={eta}, k={needed}: minimum attempts joint/side first/repeated = {counts}.")

    print("Dual bounds and Gram blocks verify all three likelihood branches by four attempts.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
