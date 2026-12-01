"""Exact finite checks for the explicit adjacent-zero flip lower bound."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path


HEIGHTS = "ch39-prime-two-zero-heights.u96be"
HEIGHTS_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
CHORDS = (244, 724, 804)
DENOMINATOR = 1734
Q = F(1, 3)
RHO, R, H_TIME = F(3, 500), F(29, 5000), F(1, 4000)
LAST_OFFSET = F(163, 500)
INNER_RADIUS = F(579, 100000)
FEJER_SIZE = 1 << 55
THRESHOLD_EXPONENT = 34850
LOG_T_MIN = 10000
LOG_LOG_T_MIN = 24150
DIRECTION_RATE = F(1, 50000)


def atan_bounds(x):
    """Alternating-series endpoints with 40 and 41 terms, for 0 < x < 1."""
    assert 0 < x < 1
    term, partial = x, F(0)
    for n in range(40):
        partial += term / (2 * n + 1)
        term *= -x * x
    return partial, partial + term / 81


def pi_bounds():
    # Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
    a_lo, a_hi = atan_bounds(F(1, 5))
    b_lo, b_hi = atan_bounds(F(1, 239))
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def theta_bounds(chord):
    scale = 1 << 80
    denominator = 2 * DENOMINATOR - chord
    radicand = chord * scale**2
    root = isqrt(radicand // denominator)
    assert denominator * root**2 <= radicand < denominator * (root + 1)**2
    # theta = 2 atan(sqrt(chord / (2*DENOMINATOR - chord))).
    lo, _ = atan_bounds(F(root, scale))
    _, hi = atan_bounds(F(root + 1, scale))
    return 2 * lo, 2 * hi


def height_bounds(data, index):
    code = int.from_bytes(data[12 * (index - 1):12 * index], "big")
    return F(2 * code - 1, 1 << 81), F(2 * code + 1, 1 << 81)


def clock_checks(pi_lo, pi_hi):
    factors = ((2, 13, 31, 61), (2, 7, 181), (2, 3, 37, 67))
    private_primes = (13, 7, 3)
    for i, (d, square, primes) in enumerate(zip(CHORDS, (4, 28, 12), factors)):
        assert d * (2 * DENOMINATOR - d) == square**2 * prod(primes)
        assert all(all(p % divisor for divisor in range(2, isqrt(p) + 1)) for p in primes)
        assert len(set(primes)) == len(primes)
        assert private_primes[i] in primes
        assert all(private_primes[i] not in other for j, other in enumerate(factors) if j != i)
        assert (2 * d) % DENOMINATOR != 0  # alpha + alpha^(-1) is not an integer.

    data = Path(__file__).with_name(HEIGHTS).read_bytes()
    assert len(data) == 12 * 72152
    assert sha256(data).hexdigest() == HEIGHTS_SHA256
    left_lo, left_hi = height_bounds(data, 48067)
    right_lo, right_hi = height_bounds(data, 48068)
    delta_lo, delta_hi = right_lo - left_hi, right_hi - left_lo
    assert LAST_OFFSET < F(32611, 100000) < delta_lo <= delta_hi < F(32612, 100000)

    reference_lo, reference_hi = theta_bounds(CHORDS[0])
    speeds = [(lo - reference_hi, hi - reference_lo)
              for lo, hi in map(theta_bounds, CHORDS[1:])]
    speed_bound = F(47, 100)
    assert all(0 < lo <= hi < speed_bound for lo, hi in speeds)
    first_lo, first_hi = speeds[0]
    sum_lo = first_lo * (left_lo + right_lo)
    sum_hi = first_hi * (left_hi + right_hi)
    turns = round((sum_lo + sum_hi) / (2 * (pi_lo + pi_hi)))
    assert turns > 0
    gap_lo = sum_lo - 2 * turns * pi_hi
    gap_hi = sum_hi - 2 * turns * pi_lo
    assert 2 * RHO < F(16, 1000) < gap_lo <= gap_hi < pi_lo

    margin = RHO - R - speed_bound * (H_TIME + delta_hi - LAST_OFFSET)
    assert margin > F(1, 50000)
    assert 2 * H_TIME < LAST_OFFSET / 2
    assert LAST_OFFSET + 2 * H_TIME < Q
    return {
        "gap_enclosure": ["0.32611", "0.32612"],
        "speed_upper": str(speed_bound),
        "first_coordinate_start_box_distance_lower": "0.016",
        "strict_window_phase_margin_lower": "0.00002",
    }


def threshold_checks(pi_upper):
    assert Q == F(1, 3)
    assert DENOMINATOR < 1 << 11
    assert Q.denominator * (1 << 7) < 1 << 9
    bandwidth = FEJER_SIZE - 1
    norm_exponent = 9 + 8 * 4 * 11 * bandwidth
    mode_count_exponent = ((2 * bandwidth + 1)**2 - 1).bit_length()
    # Two translated polynomials contribute at most 2 per nonzero coefficient.
    error_numerator_exponent = norm_exponent + 2 + mode_count_exponent
    weyl_error_exponent = 27
    required_samples_exponent = error_numerator_exponent + weyl_error_exponent
    assert required_samples_exponent < 1 << 64 <= 1 << THRESHOLD_EXPONENT

    assert 0 < INNER_RADIUS < R < 1
    buffer = R - INNER_RADIUS
    leakage = pi_upper * INNER_RADIUS / (FEJER_SIZE * buffer**2)
    mean_lower = 2 * ((INNER_RADIUS / pi_upper)**2 - leakage)
    frequency_lower = mean_lower - F(1, 1 << weyl_error_exponent)
    # N > 3T - 2, so N > 2.999T as soon as T >= 2000.
    assert (LAST_OFFSET + 2 * H_TIME) / Q < 1
    sample_rate = 1 / Q - F(2, 2000)
    assert sample_rate > 1
    proved_rate = frequency_lower * sample_rate
    assert proved_rate > DIRECTION_RATE > 0

    # Atanh series for log(2) at 1/3, with three positive terms.
    log2_lower = 2 * sum(F(1, (2*n + 1) * 3**(2*n + 1)) for n in range(3))
    assert log2_lower > F(693, 1000) > F(1, 2)
    assert 1 << (THRESHOLD_EXPONENT - 1) >= LOG_T_MIN
    assert 1 << (THRESHOLD_EXPONENT - 1) >= 2000
    assert THRESHOLD_EXPONENT * F(693, 1000) - 1 > LOG_LOG_T_MIN
    # Both zero-count terms below are in units of log(T).
    main_term = 2 * H_TIME * (1 - F(4, LOG_T_MIN)) / (2 * pi_upper)
    two_endpoint_error = 2 * F(24, 25) * (1 + F(1, LOG_T_MIN)) / LOG_LOG_T_MIN
    assert main_term > two_endpoint_error

    return {
        "T0": f"2^(2^{THRESHOLD_EXPONENT})",
        "per_event_each_direction": str(DIRECTION_RATE),
        "per_event_total": str(2 * DIRECTION_RATE),
        "proved_direction_rate_rational_lower": str(proved_rate),
        "proved_direction_rate_exceeds": "0.0000203043",
        "fejer_order": FEJER_SIZE,
        "bandwidth": bandwidth,
        "one_box_leakage_upper": str(leakage),
        "uniform_weyl_discrepancy_upper": str(F(1, 1 << weyl_error_exponent)),
        "required_weyl_samples": f"2^{required_samples_exponent}",
        "main_coefficient": str(main_term),
        "two_endpoint_error_coefficient": str(two_endpoint_error),
        "zero_count_coefficient_margin": str(main_term - two_endpoint_error),
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled (omit -O).")
    pi_upper = F(22, 7)
    pi_lo, pi_hi = pi_bounds()
    assert 3 < pi_lo < pi_hi < pi_upper < 4
    geometry = clock_checks(pi_lo, pi_hi)
    threshold = threshold_checks(pi_upper)
    assert F(threshold["proved_direction_rate_rational_lower"]) > F(
        threshold["proved_direction_rate_exceeds"]
    )
    print(json.dumps({"height_input_sha256": HEIGHTS_SHA256, **geometry, **threshold},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
