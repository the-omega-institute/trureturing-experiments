#!/usr/bin/env python3
"""Exact maximum-likelihood success for repeated Walsh readout."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import comb, isqrt, lcm, prod


LABEL_COUNT = 8


def weights(delta):
    return (1 + 7 * delta) / 8, (1 - delta) / 8


def capped_word_count(copies, cap, binomial):
    """Count ordered Walsh readouts using each label at most cap times."""
    prefix_counts = [1] + [0] * copies
    for _ in range(LABEL_COUNT):
        prefix_counts = [
            sum(
                binomial[length][count] * prefix_counts[length - count]
                for count in range(min(cap, length) + 1)
            )
            for length in range(copies + 1)
        ]
    return prefix_counts[copies]


def exact_success(copies, delta):
    """Evaluate the equal-prior optimum with rational arithmetic."""
    if copies == 0 or delta == 0:
        return Fraction(1, LABEL_COUNT)
    if delta == 1:
        return Fraction(1)

    p, q = weights(delta)
    common_denominator = lcm(p.denominator, q.denominator)
    p_integer = p.numerator * (common_denominator // p.denominator)
    q_integer = q.numerator * (common_denominator // q.denominator)
    binomial = [
        [comb(length, count) for count in range(length + 1)]
        for length in range(copies + 1)
    ]
    score_numerator = 0
    previous_count = 0
    minimum_maximum = (copies + LABEL_COUNT - 1) // LABEL_COUNT
    for max_count in range(minimum_maximum, copies + 1):
        capped_count = capped_word_count(copies, max_count, binomial)
        word_count = capped_count - previous_count
        word_likelihood_numerator = p_integer**max_count * q_integer ** (copies - max_count)
        score_numerator += word_count * word_likelihood_numerator
        previous_count = capped_count
    return Fraction(score_numerator, LABEL_COUNT * common_denominator**copies)


def exhaustive_success(copies, delta):
    """Sum the largest label likelihood independently for each ordered word."""
    p, q = weights(delta)
    common_denominator = lcm(p.denominator, q.denominator)
    p_integer = int(p * common_denominator)
    q_integer = int(q * common_denominator)
    score_numerator = 0
    for readout in product(range(LABEL_COUNT), repeat=copies):
        score_numerator += max(
            prod(p_integer if symbol == label else q_integer for symbol in readout)
            for label in range(LABEL_COUNT)
        )
    return Fraction(score_numerator, LABEL_COUNT * common_denominator**copies)


def verify_small_cases():
    cases = 0
    for delta in map(Fraction, ("0", "1/100", "1/3", "1/2", "1")):
        previous_success = Fraction(0)
        for copies in range(5):
            success = exact_success(copies, delta)
            assert success == exhaustive_success(copies, delta)
            assert previous_success <= success <= 1
            prior_gain = success - Fraction(1, LABEL_COUNT)
            assert 4 * prior_gain**2 <= (1 + 7 * delta**2) ** copies - 1
            previous_success = success
            cases += 1

        p, _ = weights(delta)
        assert exact_success(1, delta) == p
        assert exact_success(2, delta) == p

    bound_cases = 0
    for delta in map(Fraction, ("3/11", "1/2", "3/4")):
        # All square roots in the pair overlap are rational for these deltas.
        p, q = weights(delta)
        root_numerator = isqrt((p * q).numerator)
        root_denominator = isqrt((p * q).denominator)
        root = Fraction(root_numerator, root_denominator)
        assert root**2 == p * q
        overlap = 2 * root + 6 * q
        first = (p, q, q, q, q, q, q, q)
        second = (q, p, q, q, q, q, q, q)
        assert overlap == sum(
            Fraction(isqrt((left * right).numerator), isqrt((left * right).denominator))
            for left, right in zip(first, second)
        )
        for copies in range(5):
            error = 1 - exact_success(copies, delta)
            assert error <= 7 * overlap**copies
            if error <= Fraction(1, LABEL_COUNT):
                assert (1 - LABEL_COUNT * error) ** 2 <= 1 - overlap ** (2 * copies)
            bound_cases += 1

    print(f"Exhaustive ordered-word checks passed for {cases} cases.")
    print(f"Exact pair-overlap bound checks passed for {bound_cases} cases.")


def sample_bounds(delta, error):
    """Return the real-valued copy thresholds for the displayed examples."""
    with localcontext() as context:
        context.prec = 50
        delta = Decimal(delta.numerator) / delta.denominator
        error = Decimal(error.numerator) / error.denominator
        p = (1 + 7 * delta) / 8
        q = (1 - delta) / 8
        overlap_loss = delta**2 / (p.sqrt() + q.sqrt()) ** 2
        exponent = -(1 - overlap_loss).ln()
        advantage = Decimal(7) / 8 - error
        necessary = (1 + 4 * advantage**2).ln() / (1 + 7 * delta**2).ln()
        if error < Decimal(1) / 8:
            necessary = max(necessary, -(16 * error * (1 - 4 * error)).ln() / (2 * exponent))
        sufficient = (7 / error).ln() / exponent
        return necessary, sufficient


def parse_delta(value):
    try:
        delta = Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise argparse.ArgumentTypeError("expected a rational number") from error
    if not 0 <= delta <= 1:
        raise argparse.ArgumentTypeError("expected a value in [0, 1]")
    return delta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--copies", type=int, help="number of IID output copies")
    parser.add_argument("--delta", type=parse_delta, help="remaining coherence, 1 minus pinching")
    args = parser.parse_args()
    if (args.copies is None) != (args.delta is None):
        parser.error("--copies and --delta must be supplied together")
    if args.copies is not None:
        if args.copies < 0:
            parser.error("--copies must be nonnegative")
        success = exact_success(args.copies, args.delta)
        print(f"n={args.copies}, delta={args.delta}, success={success}, error={1 - success}")
        return

    verify_small_cases()
    for copies in (0, 1, 2, 3, 8):
        success = exact_success(copies, Fraction(1, 2))
        print(f"n={copies}, delta=1/2, success={success}")
    error = Fraction(1, 100)
    print(f"Real-valued copy thresholds for error at most {error} (rounded for display).")
    for delta in map(Fraction, ("1/10", "1/100", "1/1000")):
        necessary, sufficient = sample_bounds(delta, error)
        print(f"delta={delta} | necessary n >= {necessary:.3f} | sufficient n >= {sufficient:.3f}")


if __name__ == "__main__":
    main()
