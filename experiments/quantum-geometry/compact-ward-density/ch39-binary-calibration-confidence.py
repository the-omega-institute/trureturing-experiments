"""Exact binomial certificate for one prespecified single-bit detector event."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path


def binomial_lower_tail(trials, cutoff, probability):
    """P(X <= cutoff) for an integer binomial count."""
    if cutoff < 0:
        return Q(0)
    if cutoff >= trials or probability == 0:
        return Q(1)
    if probability == 1:
        return Q(0)
    a, b = probability.numerator, probability.denominator
    misses = b-a
    term = comb(trials, cutoff) * a**cutoff * misses**(trials-cutoff)
    numerator = term
    for count in range(cutoff, 0, -1):
        term, remainder = divmod(term*count*misses, (trials-count+1)*a)
        assert remainder == 0
        numerator += term
    return Q(numerator, b**trials)


def rare_event_certificate():
    """Certify rational click bounds and a distance margin for the fixed event."""
    high_upper, low_lower = Q(33, 50), Q(83, 200)
    event_high_lower, event_low_upper = Q(91, 5000), Q(227, 20000)
    tails = {
        "upper high click": binomial_lower_tail(10000, 6446, high_upper),
        "lower low click": 1 - binomial_lower_tail(10000, 4315, low_lower),
        "lower high event": 1 - binomial_lower_tail(40000, 799, event_high_lower),
        "upper low event": binomial_lower_tail(40000, 400, event_low_upper),
    }
    side_error = Q(1, 80)
    assert all(tail < side_error for tail in tails.values())
    # Cross-multiplication keeps the rejection exact over the whole box.
    margin = event_high_lower - (high_upper/low_lower)*event_low_upper
    assert margin == Q(31, 207500) > 0
    return high_upper, low_lower, margin, tails


def main():
    path = Path(__file__).resolve().with_name("ch39-single-bit-retarded-feedback.py")
    feedback = run_path(str(path))
    recover = feedback["recover_branches"]
    ph, pl = feedback["click_rates"]()
    high_upper, low_lower, margin, tails = rare_event_certificate()
    assert low_lower < pl < ph < high_upper

    # One distribution pair needs the calibration allowance, another
    # violates even the most permissive calibrated endpoint inequality.
    low_bins = (Q(1, 100), Q(99, 100))
    borderline = (Q(31, 2000), Q(1969, 2000))
    rare_high = (Q(1, 50), Q(49, 50))
    assert recover(ph, pl, borderline, low_bins) is None
    assert recover(high_upper, low_lower, borderline, low_bins) is not None
    assert recover(high_upper, low_lower, rare_high, low_bins) is None

    for label, tail in tails.items():
        print(f"{label}: one-sided tail {float(tail):.10f} < 1/80")
    print(f"exact rare-event exclusion margin {margin} with at least 95% simultaneous coverage")


if __name__ == "__main__":
    main()
