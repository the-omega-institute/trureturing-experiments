"""Exact rational checks for pointwise exclusion of local flavor windows."""

import json
from fractions import Fraction
from pathlib import Path


LOG_TWO_LOWER = Fraction(693, 1000)
TWO_PI_UPPER = Fraction(44, 7)
S_COEFFICIENT = Fraction(19, 25)
RADII = (3, 4, 9, 609)
CASES = {
    "all_pairs_ckm_light_column": 96,
    "29,443_ckm_light_column": 44,
    "31,389_ckm_light_column": 39,
}


def count_bound(width, power):
    """Check the open-interval bound for all t >= 2**(k0 - 1)."""
    k0 = 2**power
    log_t_lower = 2 ** (power - 1)
    log_log_t_lower = (power - 1) * LOG_TWO_LOWER
    assert (k0 - 1) * LOG_TWO_LOWER > log_t_lower > 2465 * 3

    # At this height the coefficient in Simonič's Theorem 1 is below 19/25.
    assert (power - 1) * Fraction("0.285") > Fraction(21, 2)
    assert 2**21 > 1400**2 and log_log_t_lower > 26
    assert (
        Fraction("0.759282") + Fraction("20.1911") / (1400 * 26)
        < S_COEFFICIENT
    )

    # log(2*pi) < 2 and the two Brent–Platt–Trudgian errors sum to less than 1.
    main_coefficient = width / TWO_PI_UPPER
    additive_loss = 2 * main_coefficient + S_COEFFICIENT / log_log_t_lower + 1
    net_coefficient = main_coefficient - 2 * S_COEFFICIENT / log_log_t_lower
    assert 0 < width < 1 and additive_loss < 2 and net_coefficient > 0
    count_floor = (log_t_lower * net_coefficient - 2) // 1
    assert count_floor >= 2 * max(RADII)
    return {
        "strict_necessary_width_lower": str(width),
        "power_in_k0_equals_two_to_power": power,
        "k0": k0,
        "log_log_t_lower": str(log_log_t_lower),
        "net_log_t_coefficient_lower": str(net_coefficient),
        "open_interval_count_strictly_greater_than": count_floor,
    }


def main():
    # The first three positive terms of the series for log(2).
    assert 2 * sum(Fraction(1, j * 3**j) for j in (1, 3, 5)) > LOG_TWO_LOWER
    # Archimedes bounds 2*pi by 44/7. Positive terms of exp(2) and exp(3)
    # give exp(2) > 7 > 2*pi and exp(3) > 13 > 10.
    assert TWO_PI_UPPER < 7
    width_certificate = Path(__file__).with_name("ch39-dyadic-local-flavor.json")
    width_cases = json.loads(width_certificate.read_text(encoding="utf-8"))["cases"]
    results = {
        case: count_bound(Fraction(width_cases[case]["strict_width_lower"]), power)
        for case, power in CASES.items()
    }
    print(json.dumps({"radii": RADII, "cases": results}, indent=2))


if __name__ == "__main__":
    main()
