"""Exact rational width certificates for the natural two-prime CKM kernel."""

from fractions import Fraction
from itertools import combinations_with_replacement
from json import dumps
from math import factorial, isqrt


def column_norm_squared(base):
    return 1 + Fraction(1, base) + Fraction(1, base ** 2)


def certify_width(width, log_upper, ratio_upper, norm_product_upper, spectral_lower):
    exp_lower = sum(log_upper ** k / factorial(k) for k in range(25))
    assert exp_lower > ratio_upper
    half_angle = width * log_upper / 2
    assert 0 < half_angle < Fraction(1, 2)
    tan_upper = half_angle / (1 - half_angle ** 2 / 2)
    spectral_upper = norm_product_upper * tan_upper ** 2 / 4
    assert spectral_upper < spectral_lower
    return {
        "width_strict_lower": str(width),
        "log_strict_upper": str(log_upper),
        "spectral_margin_strict_lower": str(spectral_lower - spectral_upper),
    }


def verify_light_column():
    sin_12 = Fraction("0.22622") - Fraction("0.22786") ** 3 / 6
    sin_23 = Fraction("0.04233") - Fraction("0.04317") ** 3 / 6
    cos_12 = 1 - Fraction("0.22786") ** 2 / 2
    cos_23 = 1 - Fraction("0.04317") ** 2 / 2
    cos_13 = 1 - Fraction("0.00385") ** 2 / 2
    sin_13_upper = Fraction("0.00385")
    lower = (
        cos_12 * cos_13,
        sin_12 * cos_23 - sin_13_upper,
        sin_12 * sin_23 - sin_13_upper,
    )
    assert all(bound > Fraction(1, 200) for bound in lower)


def verify_boundary_sum():
    cases = 0
    for length in range(1, 8):
        for zeros in combinations_with_replacement(range(3), length):
            for half_width in range((length + 1) // 2):
                for a in range(half_width, length - half_width):
                    for b in range(a, length - half_width):
                        direct = sum(
                            zeros[n + half_width] - zeros[n - half_width]
                            for n in range(a, b + 1)
                        )
                        boundary = (
                            sum(zeros[b - half_width + 1:b + half_width + 1])
                            - sum(zeros[a - half_width:a + half_width])
                        )
                        assert direct == boundary
                        span = zeros[b + half_width] - zeros[a - half_width]
                        assert 0 <= boundary <= 2 * half_width * span
                        cases += 1
    return cases


def main():
    rho_min = Fraction(99, 250000)
    spectral_lower = rho_min / (1 + rho_min) ** 2
    verify_light_column()
    primes = [
        n for n in range(2, 20000)
        if all(n % d for d in range(2, isqrt(n) + 1))
    ]
    pair_count = sum(p * q < 40000 for i, p in enumerate(primes) for q in primes[i + 1:])
    cases = (
        ("29,443", Fraction(143, 5000), Fraction(2727, 1000), Fraction(443, 29), 29, 443),
        ("31,389", Fraction(77, 2500), Fraction(253, 100), Fraction(389, 31), 31, 389),
        ("q>=1000", Fraction(13, 2000), Fraction(461, 50), Fraction(10000), 2, 1000),
        ("q<1000", Fraction(13, 2000), Fraction(25, 4), Fraction(500), 2, 3),
    )
    widths = {
        label: certify_width(
            width,
            log_upper,
            ratio_upper,
            column_norm_squared(p) * column_norm_squared(q),
            spectral_lower,
        )
        for label, width, log_upper, ratio_upper, p, q in cases
    }
    print(dumps({
        "minimum_mass_gap_ratio": str(rho_min),
        "minimum_trace_normalized_product": str(spectral_lower),
        "strict_prime_product_cap": 40000,
        "candidate_prime_pairs_before_phase_screen": pair_count,
        "width_certificates": widths,
        "boundary_sum_fixture_cases": verify_boundary_sum(),
    }, indent=2))


if __name__ == "__main__":
    main()
